if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: scripts/figures/step07_diagnosability_figures.R
# Dynamic 4-panel (2 x 2) 300-DPI PNG Stage 6 Candidate Lineage Diagnosability
# plate:
#   Panel A: Supervised morphospace (1D CV1 density when G=2; 2D CV1 vs CV2 when G>=3)
#   Panel B: Dynamic top-2 non-collinear (|r| <= 0.70) separating ecological/phenological
#            axes selected by Kruskal-Wallis eta2_H + BH q < 0.05 (morphological fallback)
#   Panel C: Ranked top 6 herbarium dichotomous key characters (median + IQR)
#   Panel D: Adaptive Genomic & Cytological Support across Tiers 1 to 4
# ==============================================================================

.S06_AXIS_LABELS <- c(
  fine_soil_sand = "Fine Soil Sand (%)",
  fine_soil_clay = "Fine Soil Clay (%)",
  fine_soil_silt = "Fine Soil Silt (%)",
  fine_soil_ph = "Rhizosphere Soil pH",
  fine_soil_om = "Soil Organic Matter (%)",
  fine_soil_cec = "Soil CEC (cmol/kg)",
  fine_soil_bd = "Soil Bulk Density (g/cm3)",
  fine_bedrock_depth_cm = "Depth to Bedrock (cm)",
  lithic_outcrop_index = "Lithic Outcrop Index (0 to 1)",
  wetland_seepage_index = "Wetland / Seepage Index (0 to 1)",
  ilr_texture_1 = "Soil Texture ILR-1 (Sand vs. Fines)",
  ilr_texture_2 = "Soil Texture ILR-2 (Silt vs. Clay)",
  soil_ca_mg_molar_ratio = "Soil Ca:Mg Molar Ratio",
  soil_ultramafic_ni_cr_index = "Ultramafic Ni/Cr Index",
  soil_carbonate_c_pct = "Soil Carbonate Carbon (%)",
  ultramafic_calcareous_gradient = "Ultramafic to Calcareous Gradient",
  topo_slope_deg = "Topographic Slope (deg)",
  topo_twi_30m = "Topographic Wetness Index (TWI)",
  topo_tpi_30m = "Topographic Position Index (TPI)",
  topo_hli_30m = "Heat Load Index (HLI)",
  elevation_m = "Elevation (m)",
  elevation = "Elevation (m)",
  bio1_temp_mean = "Mean Annual Temperature (C)",
  bio2_temp_diurnal_range = "Mean Diurnal Temp. Range (C)",
  bio3_isothermality = "Isothermality (BIO3)",
  bio4_temp_seasonality = "Temperature Seasonality (BIO4)",
  bio5_max_temp_warmest = "Max Temp. Warmest Month (C)",
  bio5_max_temp_warmest_month = "Max Temp. Warmest Month (C)",
  bio6_min_temp_coldest = "Min Temp. Coldest Month (C)",
  bio6_min_temp_coldest_month = "Min Temp. Coldest Month (C)",
  bio7_temp_annual_range = "Annual Temp. Range (C)",
  bio10_temp_warmest_qtr = "Mean Temp. Warmest Qtr (C)",
  bio11_temp_coldest_qtr = "Mean Temp. Coldest Qtr (C)",
  bio12_precip_annual = "Annual Precipitation (mm)",
  bio13_precip_wettest_month = "Wettest Month Precip. (mm)",
  bio14_precip_driest = "Driest Month Precip. (mm)",
  bio14_precip_driest_month = "Driest Month Precip. (mm)",
  bio15_precip_seasonality = "Precipitation Seasonality (BIO15)",
  bio17_precip_driest_qtr = "Driest Quarter Precip. (mm)",
  bio18_precip_warmest_qtr = "Warmest Quarter Precip. (mm)",
  summer_moisture_deficit_idx = "Summer Moisture Deficit Index",
  maritime_continentality_idx = "Maritime Continentality Index",
  hopkins_adjusted_doy = "Hopkins-Adjusted Flowering DOY",
  delta_doy_resid = "Phenology Residual (Days)",
  delta_doy = "Flowering Anomaly (Days)",
  doy = "Collection Day of Year (DOY)",
  aspect_ratio = "Blade Aspect Ratio (L/W)",
  solidity = "Blade Solidity",
  dissection_index = "Leaf Dissection Index",
  petiole_to_blade_ratio = "Petiole-to-Blade Ratio",
  basal_cordate_index = "Basal Cordate Index",
  terminal_lobe_area_frac = "Terminal Lobe Area Fraction",
  margin_serration_index = "Margin Serration Index",
  base_angle_deg = "Leaf Base Angle (deg)",
  apex_angle_deg = "Leaf Apex Angle (deg)",
  blade_length_mm = "Blade Length (mm)",
  blade_width_mm = "Blade Width (mm)",
  petiole_length_mm = "Petiole Length (mm)",
  involucre_height_mm = "Involucre Height (mm)",
  plant_height_cm = "Plant Height (cm)",
  capitula_count = "Capitula Count",
  log1p_capitulum_count = "log(1 + Capitula Count)",
  auriculate_clasping_score = "Cauline Auriculate Clasping Score",
  heteroblasty_ect_distance = "Basal-to-Cauline Heteroblasty (ECT)",
  sinus_indentation_ratio = "Sinus Indentation Ratio (0-1)", lateral_lobe_count = "Lateral Lobe Count", tooth_freq_per_cm = "Margin Tooth Freq (/cm)",
  root_spread_ar = "Root Spread Aspect Ratio", stolon_bridge_score = "Stolon Bridge Score",
  corymb_peduncle_spacing_mm = "Corymb Peduncle Spacing (mm)", corymb_span_mm = "Corymb Span (mm)", phyllary_tip_melanism_l = "Phyllary Tip Melanism (L*)"
)

.S06_NON_BASAL_TRAITS <- c("involucre_height_mm", "corymb_peduncle_spacing_mm", "corymb_span_mm", "plant_height_cm", "auriculate_clasping_score", "heteroblasty_ect_distance", "capitula_count", "log1p_capitulum_count", "phyllary_tip_melanism_l", "root_spread_ar", "stolon_bridge_score")
.s06_basal_mask <- function(df) if ("morph_tier_source" %in% names(df)) is.na(df$morph_tier_source) | !(trimws(as.character(df$morph_tier_source)) %in% c("Cauline_Only_Fallback", "Transitional_Passive")) else rep(TRUE, nrow(df))
.pretty_s06_axis_label <- function(col_name) if (col_name %in% names(.S06_AXIS_LABELS)) unname(.S06_AXIS_LABELS[[col_name]]) else gsub("_+", " ", col_name)

select_stage06_separating_eco_axes <- function(df, lineage_vec, key_df = NULL, max_axes = 2L, max_cor = 0.70) {
  valid_lin <- sort(unique(stats::na.omit(lineage_vec)))
  empty_res <- list(axes = character(0), source = "none", stats_df = data.frame())
  if (length(valid_lin) < 2L || nrow(df) < 8L) return(empty_res)

  eco_fixed <- c(
    "fine_soil_sand", "fine_soil_clay", "fine_soil_silt", "fine_soil_ph", "fine_soil_om",
    "fine_soil_cec", "fine_soil_bd", "fine_bedrock_depth_cm", "lithic_outcrop_index",
    "wetland_seepage_index", "ilr_texture_1", "ilr_texture_2", "soil_ca_mg_molar_ratio",
    "soil_ultramafic_ni_cr_index", "soil_carbonate_c_pct", "ultramafic_calcareous_gradient",
    "topo_slope_deg", "topo_twi_30m", "topo_tpi_30m", "topo_hli_30m", "elevation_m", "elevation",
    "summer_moisture_deficit_idx", "maritime_continentality_idx",
    "hopkins_adjusted_doy", "delta_doy_resid", "delta_doy"
  )
  bio_cols <- grep("^bio[0-9]+($|_)", names(df), value = TRUE)
  cand_eco <- intersect(unique(c(eco_fixed, bio_cols)), names(df))

  ed_ok <- if ("is_edaphic_eligible_coord" %in% names(df)) (!is.na(df$is_edaphic_eligible_coord) & as.logical(df$is_edaphic_eligible_coord)) else rep(TRUE, nrow(df))
  anth_ok <- if ("is_active_anthesis" %in% names(df)) (!is.na(df$is_active_anthesis) & as.logical(df$is_active_anthesis)) else rep(TRUE, nrow(df))
  ed_pat <- "soil|bedrock|lithic|wetland|ilr_|topo_|elev|ultramafic|carbonate"; ph_pat <- "doy"; bas_ok <- .s06_basal_mask(df)

  eval_pool <- function(cols, domain_tag) {
    rows <- list()
    for (cl in cols) {
      v <- suppressWarnings(as.numeric(df[[cl]]))
      mask_dom <- if (domain_tag == "ecological" && grepl(ed_pat, cl, ignore.case = TRUE)) ed_ok
        else if (domain_tag == "ecological" && grepl(ph_pat, cl, ignore.case = TRUE)) anth_ok
        else if (domain_tag == "morphological" && !(cl %in% .S06_NON_BASAL_TRAITS)) bas_ok else rep(TRUE, nrow(df))
      ok <- !is.na(lineage_vec) & mask_dom & is.finite(v)
      cnts <- table(factor(lineage_vec[ok], levels = valid_lin))
      if (any(cnts < 4L) || stats::sd(v[ok]) <= 1e-6) next
      kw <- tryCatch(stats::kruskal.test(v[ok] ~ factor(lineage_vec[ok])), error = function(e) NULL)
      if (is.null(kw) || !is.finite(kw$statistic)) next
      N_ok <- sum(ok); G_ok <- length(valid_lin)
      eta_h <- max(0.0, (as.numeric(kw$statistic) - G_ok + 1.0) / max(1.0, N_ok - G_ok))
      rows[[length(rows) + 1L]] <- data.frame(
        axis = cl, label = .pretty_s06_axis_label(cl), domain = domain_tag,
        n_obs = N_ok, kw_h = round(as.numeric(kw$statistic), 2),
        p_val = as.numeric(kw$p.value), eta2_h = round(eta_h, 4), stringsAsFactors = FALSE
      )
    }
    if (length(rows) == 0L) return(data.frame())
    rdf <- do.call(rbind, rows)
    rdf$q_val <- stats::p.adjust(rdf$p_val, method = "BH")
    rdf[order(-rdf$eta2_h, rdf$q_val), , drop = FALSE]
  }

  pick_non_collinear <- function(rdf, sig_only = TRUE) {
    if (nrow(rdf) == 0L) return(character(0))
    sub <- if (sig_only) rdf[is.finite(rdf$q_val) & rdf$q_val < 0.05 & rdf$eta2_h > 0.0, , drop = FALSE] else rdf
    if (nrow(sub) == 0L) return(character(0))
    sel <- character(0)
    for (cl in sub$axis) {
      if (length(sel) >= max_axes) break
      if (length(sel) == 0L) { sel <- cl; next }
      v_new <- suppressWarnings(as.numeric(df[[cl]]))
      cors <- vapply(sel, function(sc) {
        v_old <- suppressWarnings(as.numeric(df[[sc]]))
        ok_p <- !is.na(lineage_vec) & is.finite(v_new) & is.finite(v_old)
        if (sum(ok_p) < 6L) return(0.0)
        r <- suppressWarnings(stats::cor(v_new[ok_p], v_old[ok_p], method = "spearman"))
        if (is.finite(r)) abs(r) else 0.0
      }, numeric(1L))
      if (all(cors <= max_cor)) sel <- c(sel, cl)
    }
    sel
  }

  eco_df <- eval_pool(cand_eco, "ecological")
  sel_eco <- pick_non_collinear(eco_df, sig_only = TRUE)
  if (length(sel_eco) >= 2L) {
    return(list(axes = sel_eco, source = "ecological_significant", stats_df = eco_df))
  }

  # Fallback to top non-collinear morphological key traits when < 2 ecological axes pass BH q < 0.05
  morph_cands <- if (is.data.frame(key_df) && nrow(key_df) > 0L && "trait_name" %in% names(key_df)) {
    intersect(as.character(key_df$trait_name), names(df))
  } else {
    intersect(c("aspect_ratio", "solidity", "dissection_index", "petiole_to_blade_ratio",
                "basal_cordate_index", "margin_serration_index", "sinus_indentation_ratio",
                "base_angle_deg", "apex_angle_deg",
                "phyllary_tip_melanism_l", "log1p_capitulum_count"), names(df))
  }
  morph_df <- eval_pool(morph_cands, "morphological")
  comb_df <- rbind(eco_df, morph_df)
  if (length(sel_eco) == 1L) {
    sel_m <- pick_non_collinear(morph_df, sig_only = FALSE)
    sel_m <- setdiff(sel_m, sel_eco)
    if (length(sel_m) >= 1L) {
      return(list(axes = c(sel_eco[1L], sel_m[1L]), source = "mixed_eco_morph_fallback", stats_df = comb_df))
    }
  }
  sel_m2 <- pick_non_collinear(morph_df, sig_only = FALSE)
  if (length(sel_m2) >= 2L) {
    return(list(axes = sel_m2[1:2], source = "morphological_fallback", stats_df = comb_df))
  }
  # Final non-significant top-2 ecological fallback if morphological traits are absent
  sel_e2 <- pick_non_collinear(eco_df, sig_only = FALSE)
  list(axes = sel_e2, source = if (length(sel_e2) >= 2L) "ecological_nonsig_fallback" else "none", stats_df = comb_df)
}

.load_stage06_genomic_context <- function(df, src_dir = "") {
  ctx <- list(
    tier = "Tier_4_Cytology_Gap",
    counts = list(n_focal_nextrad_pass = 0L, n_focal_hybseq = 0L, n_focal_its = 0L, n_focal_cpdna = 0L, n_focal_waxy = 0L, n_focal_bold = 0L),
    gdi_df = data.frame(),
    polarizing_sister = "",
    reported_cytotypes = ""
  )
  cand_dirs <- unique(Filter(function(d) nzchar(d) && dir.exists(d), c(
    if (nzchar(src_dir)) file.path(src_dir, "outputs", "reports") else "",
    if (nzchar(src_dir)) file.path(dirname(src_dir), "02_complex_triage", "outputs", "reports") else "",
    if (nzchar(src_dir)) file.path(dirname(src_dir), "05_monographer_gold_audit", "outputs", "reports") else ""
  )))
  if (requireNamespace("jsonlite", quietly = TRUE)) {
    for (rd in cand_dirs) {
      mf <- file.path(rd, "genomic_tier_manifest.json")
      if (file.exists(mf)) {
        js <- tryCatch(jsonlite::fromJSON(mf, simplifyVector = TRUE), error = function(e) NULL)
        if (is.list(js) && !is.null(js$active_genomic_tier)) {
          ctx$tier <- as.character(js$active_genomic_tier)[1L]
          if (is.list(js$counts)) ctx$counts <- js$counts
          if (!is.null(js$polarizing_sister_taxon)) ctx$polarizing_sister <- as.character(js$polarizing_sister_taxon)[1L]
          break
        }
      }
    }
  }
  for (rd in cand_dirs) {
    gf <- file.path(rd, "coalescent_gdi_delimitation.csv")
    if (file.exists(gf)) {
      gd <- tryCatch(utils::read.csv(gf, stringsAsFactors = FALSE), error = function(e) data.frame())
      if (nrow(gd) > 0L) { ctx$gdi_df <- gd; break }
    }
  }
  if ("taxon_reported_cytotypes" %in% names(df)) {
    cv <- trimws(as.character(df$taxon_reported_cytotypes))
    cv <- cv[!is.na(cv) & nzchar(cv) & !(toupper(cv) %in% c("NA", "UNASSIGNED"))]
    if (length(cv) > 0L) ctx$reported_cytotypes <- names(sort(table(cv), decreasing = TRUE))[1L]
  }
  ctx
}

.build_panel_d_genomic_cytology <- function(df, lineage_vec, valid_lin, pal_cols, focal_taxon, src_dir = "") {
  gctx <- .load_stage06_genomic_context(df, src_dir = src_dir)
  tier_lbl <- gctx$tier
  cyto_note <- if (nzchar(gctx$reported_cytotypes)) paste0("Cytotypes: ", gctx$reported_cytotypes) else "Cytotypes: Unassigned"

  # Tier 1: Coalescent gdi point estimates + 95% CIs (or Undetermined_Single_Individual marker)
  gd <- gctx$gdi_df
  if (grepl("Tier_1", tier_lbl) && is.data.frame(gd) && nrow(gd) > 0L && "taxon" %in% names(gd) && "coalescent_gdi" %in% names(gd)) {
    gd$gdi_num <- suppressWarnings(as.numeric(gd$coalescent_gdi))
    gd$ci_lo <- if ("gdi_ci_low" %in% names(gd)) suppressWarnings(as.numeric(gd$gdi_ci_low)) else gd$gdi_num
    gd$ci_hi <- if ("gdi_ci_high" %in% names(gd)) suppressWarnings(as.numeric(gd$gdi_ci_high)) else gd$gdi_num
    gd$n_bio <- if ("n_samples" %in% names(gd)) suppressWarnings(as.integer(gd$n_samples)) else NA_integer_
    gd$cls <- if ("gdi_classification" %in% names(gd)) as.character(gd$gdi_classification) else ""
    gd$lbl <- ifelse(is.finite(gd$n_bio), sprintf("%s (n=%d)", gd$taxon, gd$n_bio), as.character(gd$taxon))
    gd <- gd[seq_len(min(nrow(gd), 8L)), , drop = FALSE]
    gd$lbl <- factor(gd$lbl, levels = rev(unique(gd$lbl)))
    gd$is_det <- is.finite(gd$gdi_num) & !grepl("Undetermined", gd$cls, ignore.case = TRUE)
    gd$plot_x <- ifelse(gd$is_det, gd$gdi_num, 0.50)
    gd$status_tag <- ifelse(!gd$is_det, "Undetermined (n<2)",
                            ifelse(gd$gdi_num > 0.70, "Distinct (>0.70)",
                                   ifelse(gd$gdi_num < 0.20, "Conspecific (<0.20)", "Ambiguous (0.20-0.70)")))
    st_pal <- c("Distinct (>0.70)" = "#009E73", "Ambiguous (0.20-0.70)" = "#E69F00",
                "Conspecific (<0.20)" = "#D55E00", "Undetermined (n<2)" = "#7F7F7F")
    p_d <- ggplot2::ggplot(gd, ggplot2::aes(x = .data$plot_x, y = .data$lbl, color = .data$status_tag)) +
      ggplot2::geom_vline(xintercept = c(0.20, 0.70), linetype = "dashed", color = "#666666", linewidth = 0.5) +
      ggplot2::geom_errorbarh(
        data = gd[gd$is_det & is.finite(gd$ci_lo) & is.finite(gd$ci_hi), , drop = FALSE],
        ggplot2::aes(xmin = .data$ci_lo, xmax = .data$ci_hi), height = 0.22, linewidth = 0.7
      ) +
      ggplot2::geom_point(ggplot2::aes(shape = .data$is_det), size = 2.6, stroke = 0.9) +
      ggplot2::scale_color_manual(values = st_pal, name = "Coalescent Call") +
      ggplot2::scale_shape_manual(values = c("TRUE" = 1L, "FALSE" = 4L), guide = "none") +
      ggplot2::coord_cartesian(xlim = c(0.0, 1.0)) +
      ggplot2::labs(
        title = "D. Genomic & Cytological Support (Tier 1 nextRAD)",
        subtitle = sprintf("Coalescent gdi (95%% CI); %s", cyto_note),
        x = "Genealogical Divergence Index (gdi)", y = NULL
      ) +
      theme_packera_pub(base_size = 9.0) +
      ggplot2::theme(legend.position = "bottom")
    return(p_d)
  }

  # Tier 2 / Tier 3: Public sequence locus coverage + cytotypes
  cnt <- gctx$counts
  loc_df <- data.frame(
    Stream = factor(c("nextRAD", "HybSeq", "ITS/ETS", "cpDNA", "waxy", "BOLD"),
                    levels = c("BOLD", "waxy", "cpDNA", "ITS/ETS", "HybSeq", "nextRAD")),
    Count = as.integer(c(
      if (!is.null(cnt$n_focal_nextrad_pass)) cnt$n_focal_nextrad_pass else 0L,
      if (!is.null(cnt$n_focal_hybseq)) cnt$n_focal_hybseq else 0L,
      if (!is.null(cnt$n_focal_its)) cnt$n_focal_its else 0L,
      if (!is.null(cnt$n_focal_cpdna)) cnt$n_focal_cpdna else 0L,
      if (!is.null(cnt$n_focal_waxy)) cnt$n_focal_waxy else 0L,
      if (!is.null(cnt$n_focal_bold)) cnt$n_focal_bold else 0L
    )),
    stringsAsFactors = FALSE
  )
  # Add per-lineage ploidy summary if available
  pl_v <- if ("voucher_ploidy_level" %in% names(df)) suppressWarnings(as.integer(df$voucher_ploidy_level)) else rep(NA_integer_, nrow(df))
  n_pl_v <- if (any(!is.na(lineage_vec))) sum(is.finite(pl_v) & !is.na(lineage_vec)) else sum(is.finite(pl_v))
  tier_pretty <- gsub("_", " ", tier_lbl)
  sis_note <- if (nzchar(gctx$polarizing_sister)) sprintf(" | Sister: %s", gctx$polarizing_sister) else ""
  sub_txt <- sprintf("%s | %s (vouchers w/ ploidy=%d)%s", tier_pretty, cyto_note, n_pl_v, sis_note)

  ggplot2::ggplot(loc_df, ggplot2::aes(x = .data$Count, y = .data$Stream)) +
    ggplot2::geom_col(fill = "#0072B2", alpha = 0.25, color = "#0072B2", linewidth = 0.6, width = 0.6) +
    ggplot2::geom_text(ggplot2::aes(label = as.character(.data$Count)), hjust = -0.3, size = 3.0, color = "#222222") +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.0, 0.22))) +
    ggplot2::labs(
      title = sprintf("D. Genomic & Cytological Support (%s)", focal_taxon),
      subtitle = sub_txt,
      x = "Available Focal Sequence Records", y = NULL
    ) +
    theme_packera_pub(base_size = 9.0)
}

render_lineage_diagnosability_png <- function(
  df, lineage_vec, oof_res, key_df, focal_taxon, out_png,
  sep_axes_res = NULL, src_dir = ""
) {
  if (!requireNamespace("ggplot2", quietly = TRUE) || !exists("save_packera_png_300", mode = "function")) return(invisible(NULL))
  valid_lin <- sort(unique(stats::na.omit(lineage_vec)))
  if (length(valid_lin) < 2L || !isTRUE(oof_res$available)) {
    if (exists("render_single_lineage_cohesion_png", mode = "function")) {
      return(render_single_lineage_cohesion_png(df, focal_taxon, out_png, src_dir = src_dir))
    }
    return(invisible(NULL))
  }
  G <- length(valid_lin)

  pal_cols <- if (exists("TOL_OKABE_24")) unname(TOL_OKABE_24[seq_along(valid_lin)]) else c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00")[((seq_along(valid_lin) - 1L) %% 5L) + 1L]
  names(pal_cols) <- valid_lin
  shp_vals <- stats::setNames(c(0L, 1L, 2L, 5L, 6L)[((seq_along(valid_lin) - 1L) %% 5L) + 1L], valid_lin)
  g_leg <- ggplot2::guide_legend(nrow = if (G >= 4L) 2L else 1L, byrow = TRUE)

  # Panel A: 1D CV1 density + hollow specimen strip when G == 2; 2D CV1 vs CV2 when G >= 3
  bas_m_fig <- .s06_basal_mask(df); ok_a1 <- !is.na(lineage_vec) & bas_m_fig & is.finite(oof_res$cv1)
  if (G == 2L) {
    df_a <- data.frame(cv1 = oof_res$cv1[ok_a1], lineage = factor(lineage_vec[ok_a1], levels = valid_lin))
    p1 <- ggplot2::ggplot(df_a, ggplot2::aes(x = .data$cv1, color = .data$lineage, fill = .data$lineage)) +
      ggplot2::geom_density(alpha = 0.14, linewidth = 0.85) +
      ggplot2::geom_point(ggplot2::aes(y = -0.02 - 0.03 * as.numeric(.data$lineage), shape = .data$lineage),
                          size = 1.8, stroke = 0.75, alpha = 0.85,
                          position = ggplot2::position_jitter(height = 0.008, width = 0.0, seed = 42L)) +
      ggplot2::scale_color_manual(values = pal_cols, name = "Candidate Lineage") +
      ggplot2::scale_fill_manual(values = pal_cols, name = "Candidate Lineage") +
      ggplot2::scale_shape_manual(values = shp_vals, name = "Candidate Lineage") +
      ggplot2::labs(
        title = sprintf("A. Supervised Morphospace (%s)", focal_taxon),
        subtitle = sprintf("1D CV1 (G=2) | Spatially blocked OOF accuracy = %.1f%%", 100.0 * oof_res$global_oof_acc),
        x = "Canonical Variate 1 (CV1, 100% discriminating axis)", y = "Kernel Density"
      ) +
      theme_packera_pub(base_size = 9.0)
  } else {
    ok_a2 <- ok_a1 & is.finite(oof_res$cv2)
    df_a <- data.frame(cv1 = oof_res$cv1[ok_a2], cv2 = oof_res$cv2[ok_a2], lineage = factor(lineage_vec[ok_a2], levels = valid_lin))
    p1 <- ggplot2::ggplot(df_a, ggplot2::aes(x = .data$cv1, y = .data$cv2, color = .data$lineage, shape = .data$lineage)) +
      ggplot2::geom_point(size = 1.9, stroke = 0.75, alpha = 0.85) +
      ggplot2::stat_ellipse(level = 0.75, linewidth = 0.7, linetype = "dashed") +
      ggplot2::scale_color_manual(values = pal_cols, name = "Candidate Lineage") +
      ggplot2::scale_shape_manual(values = shp_vals, name = "Candidate Lineage") +
      ggplot2::guides(color = g_leg, shape = g_leg) +
      ggplot2::labs(title = sprintf("A. Supervised Morphospace (%s)", focal_taxon), subtitle = sprintf("Spatially blocked OOF accuracy = %.1f%% (dashed = 75%% ellipse)", 100.0 * oof_res$global_oof_acc), x = "Canonical Variate 1 (CV1)", y = "Canonical Variate 2 (CV2)") +
      theme_packera_pub(base_size = 9.0)
  }

  # Panel B: Dynamic top-2 non-collinear separating ecological/phenological axes (or morphological fallback)
  if (is.null(sep_axes_res)) sep_axes_res <- select_stage06_separating_eco_axes(df, lineage_vec, key_df = key_df)
  ax <- sep_axes_res$axes
  p2 <- NULL
  if (length(ax) >= 2L && all(ax[1:2] %in% names(df))) {
    st_b <- sep_axes_res$stats_df; m_ax <- if (is.data.frame(st_b) && "domain" %in% names(st_b)) st_b$axis[st_b$domain == "morphological"] else character(0)
    xv <- suppressWarnings(as.numeric(df[[ax[1L]]])); if ((ax[1L] %in% m_ax) && !(ax[1L] %in% .S06_NON_BASAL_TRAITS)) xv[!bas_m_fig] <- NA_real_
    yv <- suppressWarnings(as.numeric(df[[ax[2L]]])); if ((ax[2L] %in% m_ax) && !(ax[2L] %in% .S06_NON_BASAL_TRAITS)) yv[!bas_m_fig] <- NA_real_
    ok_b <- !is.na(lineage_vec) & is.finite(xv) & is.finite(yv)
    if (sum(ok_b) >= 8L) {
      r1 <- st_b[st_b$axis == ax[1L], , drop = FALSE]; r2 <- st_b[st_b$axis == ax[2L], , drop = FALSE]
      e1 <- if (nrow(r1) >= 1L) sprintf("eta2=%.2f", r1$eta2_h[1L]) else ""
      e2 <- if (nrow(r2) >= 1L) sprintf("eta2=%.2f", r2$eta2_h[1L]) else ""
      b_title <- if (sep_axes_res$source == "ecological_significant") "B. Top Ecological / Phenological Partitioning"
        else if (sep_axes_res$source == "mixed_eco_morph_fallback") "B. Top Ecological & Morphological Axes"
        else if (sep_axes_res$source == "morphological_fallback") "B. Top Morphological Axes (No Sig. Eco. Split)"
        else "B. Top Ecological Gradient (BH q >= 0.05)"
      df_b <- data.frame(x_ax = xv[ok_b], y_ax = yv[ok_b], lineage = factor(lineage_vec[ok_b], levels = valid_lin))
      p2 <- ggplot2::ggplot(df_b, ggplot2::aes(x = .data$x_ax, y = .data$y_ax, color = .data$lineage, shape = .data$lineage)) +
        ggplot2::geom_point(size = 1.9, stroke = 0.75, alpha = 0.85) +
        ggplot2::scale_color_manual(values = pal_cols, guide = "none") +
        ggplot2::scale_shape_manual(values = shp_vals, guide = "none") +
        ggplot2::labs(
          title = b_title,
          subtitle = paste(strwrap(sprintf("Selected non-collinear axes: %s (%s) vs. %s (%s)",
            .pretty_s06_axis_label(ax[1L]), e1, .pretty_s06_axis_label(ax[2L]), e2), width = 56L), collapse = "\n"),
          x = .pretty_s06_axis_label(ax[1L]), y = .pretty_s06_axis_label(ax[2L])
        ) +
        theme_packera_pub(base_size = 9.0)
    }
  }
  if (is.null(p2)) {
    p2 <- ggplot2::ggplot() +
      ggplot2::annotate("text", x = 0.5, y = 0.5, label = "Insufficient finite ecological or trait coverage\nfor bivariate partitioning panel.", size = 3.2) +
      ggplot2::theme_void() + ggplot2::labs(title = "B. Ecological / Phenological Partitioning")
  }

  # Panel C: Top ranked dichotomous key characters (standardized median + IQR across lineages)
  p3 <- NULL
  if (is.data.frame(key_df) && nrow(key_df) > 0L && "trait_name" %in% names(key_df)) {
    top_k <- utils::head(key_df[key_df$trait_name %in% names(df), , drop = FALSE], 6L)
    if (nrow(top_k) >= 1L) {
      c_rows <- list()
      for (ri in seq_len(nrow(top_k))) {
        tr <- as.character(top_k$trait_name[ri]); vv <- suppressWarnings(as.numeric(df[[tr]]))
        if (!(tr %in% .S06_NON_BASAL_TRAITS)) vv[!bas_m_fig] <- NA_real_
        ok_t <- !is.na(lineage_vec) & is.finite(vv)
        if (sum(ok_t) < 6L || stats::sd(vv[ok_t]) <= 1e-6) next
        zv <- (vv - stats::median(vv[ok_t])) / max(1.4826 * stats::mad(vv[ok_t], constant = 1.0), stats::sd(vv[ok_t]), 1e-6)
        star_tok <- if (isTRUE(top_k$has_non_overlapping_iqr[ri])) " *" else ""
        tr_lbl <- sprintf("%s (eta2=%.2f%s)", .pretty_s06_axis_label(tr), as.numeric(top_k$eta_sq[ri]), star_tok)
        for (gl in valid_lin) {
          zg <- zv[ok_t & lineage_vec == gl]
          if (length(zg) < 2L) next
          qs <- as.numeric(stats::quantile(zg, c(0.25, 0.50, 0.75), na.rm = TRUE))
          c_rows[[length(c_rows) + 1L]] <- data.frame(
            trait = tr_lbl, lineage = gl, q25 = qs[1L], med = qs[2L], q75 = qs[3L], stringsAsFactors = FALSE
          )
        }
      }
      if (length(c_rows) > 0L) {
        df_c <- do.call(rbind, c_rows)
        df_c$trait <- factor(df_c$trait, levels = rev(unique(df_c$trait)))
        df_c$lineage <- factor(df_c$lineage, levels = valid_lin)
        p3 <- ggplot2::ggplot(df_c, ggplot2::aes(y = .data$trait, x = .data$med, color = .data$lineage, shape = .data$lineage)) +
          ggplot2::geom_vline(xintercept = 0.0, linetype = "dotted", color = "#888888", linewidth = 0.45) +
          ggplot2::geom_errorbar(ggplot2::aes(xmin = .data$q25, xmax = .data$q75),
                                 orientation = "y", width = 0.22, linewidth = 0.7, position = ggplot2::position_dodge(width = 0.45)) +
          ggplot2::geom_point(size = 2.2, stroke = 0.8, position = ggplot2::position_dodge(width = 0.45)) +
          ggplot2::scale_color_manual(values = pal_cols, guide = "none") +
          ggplot2::scale_shape_manual(values = shp_vals, guide = "none") +
          ggplot2::labs(
            title = "C. Top Ranked Herbarium Key Characters",
            subtitle = "Robust z-score median & IQR (* = non-overlapping IQR)",
            x = "Standardized Trait Offset (Robust Z)", y = NULL
          ) +
          theme_packera_pub(base_size = 9.0)
      }
    }
  }
  if (is.null(p3)) {
    p3 <- ggplot2::ggplot() +
      ggplot2::annotate("text", x = 0.5, y = 0.5, label = "Zero key traits met coverage threshold.", size = 3.2) +
      ggplot2::theme_void() + ggplot2::labs(title = "C. Top Ranked Herbarium Key Characters")
  }

  # Panel D: Adaptive Genomic & Cytological Support
  p4 <- .build_panel_d_genomic_cytology(df, lineage_vec, valid_lin, pal_cols, focal_taxon, src_dir = src_dir)

  if (requireNamespace("patchwork", quietly = TRUE)) {
    comb <- (p1 + p2) / (p3 + p4) + patchwork::plot_layout(guides = "collect") &
      ggplot2::theme(legend.position = "bottom", legend.text = ggplot2::element_text(size = 8.0, margin = ggplot2::margin(r = 8)))
    save_packera_png_300(comb, out_png, width = 13.5, height = 10.6, dpi = 300L)
  } else {
    save_packera_png_300(p1, out_png, width = 7.5, height = 5.6, dpi = 300L)
  }
  invisible(sep_axes_res)
}
