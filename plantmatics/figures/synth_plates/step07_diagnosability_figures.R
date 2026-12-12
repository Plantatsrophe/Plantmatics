if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/figures/synth_plates/step07_diagnosability_figures.R
# Dynamic 5-panel ((A | B | C) / (D | E)) 300-DPI PNG Stage 6 Diagnosability:
#   Panel A: Projected EPSG:5070 Geographic Distribution & Type Localities
#   Panel B: Supervised morphospace (1D CV1 density when G=2; 2D CV1/CV2 G>=3)
#   Panel C: Top-2 non-collinear (|r| <= 0.70) ecological/phenological axes
#   Panel D: Ranked top 6 herbarium dichotomous key characters (median + IQR)
#   Panel E: Adaptive Genomic & Cytological Support across Tiers 1 to 4
# Pure POSIX ERE; 300-DPI PNG-only.
# ==============================================================================

.S06_AXIS_LABELS <- c(
  fine_soil_sand = "Fine Soil Sand (%)", fine_soil_clay = "Fine Soil Clay (%)", fine_soil_silt = "Fine Soil Silt (%)",
  fine_soil_ph = "Rhizosphere Soil pH", fine_soil_om = "Soil Organic Matter (%)", fine_soil_cec = "Soil CEC (cmol+/kg)",
  fine_soil_bd = "Soil Bulk Density (g/cm\u00b3)", fine_bedrock_depth_cm = "Depth to Bedrock (cm)",
  outcrop_ler_10km = "Outcrop Enrichment Ratio (log10 LER, 10 km)",
  ssurgo_disk_outcrop_prob = "Uncertainty-Disk Rock Outcrop Prob.",
  ssurgo_disk_lithic_prob = "Uncertainty-Disk Lithic Soil Prob.",
  ssurgo_disk_hydric_prob = "Uncertainty-Disk Hydric Soil Prob.",
  solus_lithicdpt_q05_cm = "SOLUS100 Lithic Depth 5th Pct (cm)",
  dtb_abs_cm_250m = "Absolute Depth to Bedrock (cm, 250 m)",
  r_horizon_prob_250m = "Shallow R-Horizon Bedrock Prob. (%)",
  sedimentary_thickness_m = "Regolith / Sedimentary Thickness (m)",
  lithic_outcrop_index = "Lithic Outcrop Index (0 to 1)", wetland_seepage_index = "Wetland / Seepage Index (0 to 1)",
  ilr_texture_1 = "Soil Texture ILR-1 (Sand vs. Fines)", ilr_texture_2 = "Soil Texture ILR-2 (Silt vs. Clay)",
  soil_ca_mg_molar_ratio = "Soil Ca:Mg Molar Ratio", soil_ultramafic_ni_cr_index = "Ultramafic Ni/Cr Index",
  soil_carbonate_c_pct = "Soil Carbonate Carbon (%)", ultramafic_calcareous_gradient = "Ultramafic to Calcareous Gradient",
  topo_slope_deg = "Topographic Slope (\u00b0)", topo_twi_30m = "Topographic Wetness Index (TWI)",
  topo_tpi_30m = "Topographic Position Index (30 m TPI)", topo_tpi_100m = "Local Micro-Relief TPI (100 m)",
  topo_tpi_1000m = "Mesoscale Landform TPI (1000 m)", topo_hli_30m = "Heat Load Index (HLI)",
  elevation_m = "Elevation (m)", elevation = "Elevation (m)",
  bio1_temp_mean = "Mean Annual Temperature (\u00b0C)", bio2_temp_diurnal_range = "Mean Diurnal Temp. Range (\u00b0C)",
  bio3_isothermality = "Isothermality (BIO3, %)", bio4_temp_seasonality = "Temperature Seasonality (BIO4)",
  bio5_max_temp_warmest = "Max Temp. Warmest Month (\u00b0C)", bio5_max_temp_warmest_month = "Max Temp. Warmest Month (\u00b0C)",
  bio6_min_temp_coldest = "Min Temp. Coldest Month (\u00b0C)", bio6_min_temp_coldest_month = "Min Temp. Coldest Month (\u00b0C)",
  bio7_temp_annual_range = "Annual Temp. Range (\u00b0C)", bio8_temp_wettest_qtr = "Mean Temp. Wettest Qtr (\u00b0C)",
  bio8_mean_temp_wettest_qtr = "Mean Temp. Wettest Qtr (\u00b0C)", bio9_temp_driest_qtr = "Mean Temp. Driest Qtr (\u00b0C)",
  bio9_mean_temp_driest_qtr = "Mean Temp. Driest Qtr (\u00b0C)", bio10_temp_warmest_qtr = "Mean Temp. Warmest Qtr (\u00b0C)",
  bio11_temp_coldest_qtr = "Mean Temp. Coldest Qtr (\u00b0C)", bio12_precip_annual = "Annual Precipitation (mm)",
  bio13_precip_wettest_month = "Wettest Month Precip. (mm)", bio14_precip_driest = "Driest Month Precip. (mm)",
  bio14_precip_driest_month = "Driest Month Precip. (mm)", bio15_precip_seasonality = "Precipitation Seasonality (BIO15, CV%)",
  bio16_precip_wettest_qtr = "Wettest Quarter Precip. (mm)", bio17_precip_driest_qtr = "Driest Quarter Precip. (mm)",
  bio18_precip_warmest_qtr = "Warmest Quarter Precip. (mm)", bio19_precip_coldest_qtr = "Coldest Quarter Precip. (mm)",
  summer_moisture_deficit_idx = "Summer Moisture Deficit Index", maritime_continentality_idx = "Maritime Continentality Index",
  hopkins_adjusted_doy = "Hopkins-Adjusted Flowering DOY", delta_doy_resid = "Phenology Residual (\u0394DOY, days)",
  delta_doy = "Flowering Anomaly (\u0394DOY, days)", doy = "Collection Day of Year (DOY)",
  aspect_ratio = "Blade Aspect Ratio (L / W)", solidity = "Blade Solidity", dissection_index = "Leaf Dissection Index",
  petiole_to_blade_ratio = "Petiole-to-Blade Ratio", basal_cordate_index = "Basal Cordate Index",
  terminal_lobe_area_frac = "Terminal Lobe Area Fraction", margin_serration_index = "Margin Serration Index",
  base_angle_deg = "Leaf Base Angle (\u00b0)", apex_angle_deg = "Leaf Apex Angle (\u00b0)",
  blade_length_mm = "Blade Length (mm)", blade_width_mm = "Blade Width (mm)", petiole_length_mm = "Petiole Length (mm)",
  involucre_height_mm = "Involucre Height (mm)", plant_height_cm = "Plant Height (cm)",
  capitula_count = "Capitula Count", log1p_capitulum_count = "log(1 + Capitula Count)",
  auriculate_clasping_score = "Cauline Auriculate Clasping Score", heteroblasty_ect_distance = "Basal-to-Cauline Heteroblasty (ECT)",
  sinus_indentation_ratio = "Sinus Indentation Ratio (0 to 1)", lateral_lobe_count = "Lateral Lobe Count", tooth_freq_per_cm = "Margin Tooth Freq (/cm)",
  root_spread_ar = "Underground Clonality Index", stolon_bridge_score = "Stolon Bridge Score",
  vest_wool_whiteness_idx = "Leaf Wool Whiteness Index", vest_white_wool_frac = "Leaf White Wool Fraction",
  axil_wool_gabor_aniso = "Axil Wool Gabor Anisotropy", axil_wool_glcm_contrast = "Axil Wool GLCM Contrast",
  abaxial_cie_l_sheet_delta = "Abaxial Leaf Brightness (\u0394L*)",
  corymb_peduncle_spacing_mm = "Corymb Peduncle Spacing (mm)", corymb_span_mm = "Corymb Span (mm)", phyllary_tip_melanism_l = "Phyllary Tip Melanism (L*)"
)

.S06_NON_BASAL_TRAITS <- c("involucre_height_mm", "corymb_peduncle_spacing_mm", "corymb_span_mm", "plant_height_cm", "auriculate_clasping_score", "heteroblasty_ect_distance", "capitula_count", "log1p_capitulum_count", "phyllary_tip_melanism_l", "root_spread_ar", "stolon_bridge_score")
.s06_basal_mask <- function(df) if ("morph_tier_source" %in% names(df)) is.na(df$morph_tier_source) | !(trimws(as.character(df$morph_tier_source)) %in% c("Cauline_Only_Fallback", "Transitional_Passive")) else rep(TRUE, nrow(df))
.pretty_s06_axis_label <- function(col_name) if (col_name %in% names(.S06_AXIS_LABELS)) unname(.S06_AXIS_LABELS[[col_name]]) else if (exists("humanize_trait_or_axis_label_r", mode = "function")) humanize_trait_or_axis_label_r(col_name) else gsub("_+", " ", col_name)
.open_theme_s06 <- function(base_size = 10.4) theme_plantmatics_pub(base_size = base_size) + ggplot2::theme(panel.border = ggplot2::element_blank(), axis.line = ggplot2::element_line(color = "#475569", linewidth = 0.55))
.int_breaks_s06 <- function(lim) { b <- unique(round(pretty(lim))); b[b >= 0] }

.build_stage06_map_panel_gg <- function(df, grp_vec, grp_lvls, pal_cols, shp_vals, title_txt = "A. Geographic Range & Type Localities") {
  lon_c <- if ("decimalLongitude" %in% names(df)) "decimalLongitude" else if ("longitude" %in% names(df)) "longitude" else ""
  lat_c <- if ("decimalLatitude" %in% names(df)) "decimalLatitude" else if ("latitude" %in% names(df)) "latitude" else ""
  if (!nzchar(lon_c) || !nzchar(lat_c)) return(empty_packera_panel_gg(title_txt, "No geographic coordinates staged.", base_size = 10.4, text_size = 3.4))
  dm <- df; dm$.grp_map <- as.character(grp_vec)
  if ("ecotype_assignment_tier" %in% names(dm)) dm <- dm[is.na(dm$ecotype_assignment_tier) | dm$ecotype_assignment_tier != "Passive_Quarantined" | (if ("is_type_specimen" %in% names(dm)) (!is.na(dm$is_type_specimen) & as.logical(dm$is_type_specimen)) else FALSE), , drop = FALSE]
  dm <- dm[!is.na(dm$.grp_map) & nzchar(dm$.grp_map), , drop = FALSE]
  if (nrow(dm) == 0L) return(empty_packera_panel_gg(title_txt, "No georeferenced records assigned to groups.", base_size = 10.4, text_size = 3.4))
  mf <- if (exists("filter_map_occurrences_r", mode = "function")) filter_map_occurrences_r(dm, lon_col = lon_c, lat_col = lat_c) else list(clean_df = dm, uncertain_type_df = dm[0L, , drop = FALSE], n_quarantined_non_type = 0L)
  c_df <- mf$clean_df; u_df <- mf$uncertain_type_df; n_q <- as.integer(mf$n_quarantined_non_type %||% 0L)
  all_m <- if (nrow(u_df) > 0L) rbind(c_df, u_df) else c_df
  if (nrow(all_m) == 0L) return(empty_packera_panel_gg(title_txt, "Zero clean non-centroid coordinates.", base_size = 10.4, text_size = 3.4))

  if (exists("build_na_projected_basemap_gg", mode = "function") && exists("project_lonlat_points_r", mode = "function")) {
    ctx <- build_na_projected_basemap_gg(all_m[[lon_c]], all_m[[lat_c]], target_crs = 5070L)
    pts <- if (nrow(c_df) > 0L) project_lonlat_points_r(c_df, ctx, lon_col = lon_c, lat_col = lat_c) else c_df[0L, , drop = FALSE]
    pts_u <- if (nrow(u_df) > 0L) project_lonlat_points_r(u_df, ctx, lon_col = lon_c, lat_col = lat_c) else u_df[0L, , drop = FALSE]
    pm <- ctx$plot
    if (nrow(pts) > 0L) {
      pts$.grp_f <- factor(pts$.grp_map, levels = grp_lvls)
      ord_g <- names(sort(table(pts$.grp_map), decreasing = TRUE))
      for (g_nm in ord_g) {
        sub_g <- pts[pts$.grp_map == g_nm, , drop = FALSE]; n_g <- nrow(sub_g)
        if (n_g > 1100L) sub_g <- sub_g[unique(round(seq(1L, n_g, length.out = 1100L))), , drop = FALSE]
        is_maj <- n_g > 350L
        if (!is_maj) pm <- pm + ggplot2::geom_point(data = sub_g, ggplot2::aes(x = .data$map_x, y = .data$map_y), shape = 16L, size = 3.3, color = "white", alpha = 0.78, inherit.aes = FALSE, show.legend = FALSE)
        pm <- pm + ggplot2::geom_point(data = sub_g, ggplot2::aes(x = .data$map_x, y = .data$map_y, color = .data$.grp_f, shape = .data$.grp_f), size = if (is_maj) 1.55 else 2.4, stroke = if (is_maj) 0.58 else 0.98, alpha = if (is_maj) 0.36 else 0.92, fill = NA, inherit.aes = FALSE, show.legend = FALSE)
      }
    }
    pts_t <- if (nrow(pts) > 0L && nrow(pts_u) > 0L) rbind(pts[, intersect(names(pts), names(pts_u)), drop = FALSE], pts_u[, intersect(names(pts), names(pts_u)), drop = FALSE]) else if (nrow(pts_u) > 0L) pts_u else pts
    if (nrow(pts_t) > 0L && exists("add_nomenclatural_type_layer_gg", mode = "function")) pm <- add_nomenclatural_type_layer_gg(pm, pts_t, x_col = "map_x", y_col = "map_y", show_uncertain_coord = TRUE)
    is_tight <- nrow(pts) >= 2L && max(diff(range(suppressWarnings(as.numeric(c_df[[lon_c]])), na.rm = TRUE)), diff(range(suppressWarnings(as.numeric(c_df[[lat_c]])), na.rm = TRUE))) < 0.25
    if (is_tight) {
      st_v <- if ("stateProvince" %in% names(c_df)) trimws(as.character(c_df$stateProvince)) else ""
      st_v <- st_v[!is.na(st_v) & nzchar(st_v) & !(toupper(st_v) %in% c("NA", "UNKNOWN"))]
      st_lbl <- if (length(st_v) > 0L) paste0(names(sort(table(st_v), decreasing = TRUE))[1L], " endemic cluster") else "Single endemic locality"
      pm <- pm + ggplot2::annotate("label", x = mean(pts$map_x, na.rm = TRUE), y = mean(pts$map_y, na.rm = TRUE), label = sprintf("%s (n = %d)", st_lbl, nrow(pts)), vjust = -1.25, size = 2.65, fontface = "bold", color = "#0F172A", fill = grDevices::adjustcolor("white", alpha.f = 0.90), linewidth = 0.25)
    }
    sub_m <- sprintf("EPSG:5070 Albers (n = %d sheets%s)", nrow(pts), if (n_q > 0L) sprintf("; %d centroid%s excl.", n_q, ifelse(n_q == 1L, "", "s")) else "")
    return(pm + ggplot2::scale_color_manual(values = pal_cols, drop = FALSE) + ggplot2::scale_shape_manual(values = shp_vals, drop = FALSE) +
      ggplot2::labs(title = title_txt, subtitle = sub_m) + theme_plantmatics_pub(base_size = 10.4) +
      ggplot2::theme(panel.background = ggplot2::element_rect(fill = "#EEF4F8", color = NA), legend.position = "none"))
  }
  empty_packera_panel_gg(title_txt, "Projected basemap helper unavailable.", base_size = 10.4, text_size = 3.4)
}

select_stage06_separating_eco_axes <- function(df, lineage_vec, key_df = NULL, max_axes = 2L, max_cor = 0.70) {
  valid_lin <- sort(unique(stats::na.omit(lineage_vec)))
  empty_res <- list(axes = character(0), source = "none", stats_df = data.frame())
  if (length(valid_lin) < 2L || nrow(df) < 8L) return(empty_res)

  eco_fixed <- c(
    "outcrop_ler_10km", "ssurgo_disk_outcrop_prob", "ssurgo_disk_lithic_prob", "ssurgo_disk_hydric_prob",
    "solus_lithicdpt_q05_cm", "dtb_abs_cm_250m", "r_horizon_prob_250m", "sedimentary_thickness_m",
    "fine_soil_sand", "fine_soil_clay", "fine_soil_silt", "fine_soil_ph", "fine_soil_om",
    "fine_soil_cec", "fine_soil_bd", "fine_bedrock_depth_cm", "lithic_outcrop_index",
    "wetland_seepage_index", "ilr_texture_1", "ilr_texture_2", "soil_ca_mg_molar_ratio",
    "soil_ultramafic_ni_cr_index", "soil_carbonate_c_pct", "ultramafic_calcareous_gradient",
    "topo_slope_deg", "topo_twi_30m", "topo_tpi_30m", "topo_tpi_100m", "topo_tpi_1000m", "topo_hli_30m", "elevation_m", "elevation",
    "summer_moisture_deficit_idx", "maritime_continentality_idx", "hopkins_adjusted_doy", "delta_doy_resid", "delta_doy"
  )
  cand_eco <- intersect(unique(c(eco_fixed, grep("^bio[0-9]+($|_)", names(df), value = TRUE))), names(df))
  ed_ok <- if ("is_edaphic_eligible_coord" %in% names(df)) (!is.na(df$is_edaphic_eligible_coord) & as.logical(df$is_edaphic_eligible_coord)) else rep(TRUE, nrow(df))
  anth_ok <- if ("is_active_anthesis" %in% names(df)) (!is.na(df$is_active_anthesis) & as.logical(df$is_active_anthesis)) else rep(TRUE, nrow(df))
  ed_pat <- "soil|bedrock|lithic|outcrop|solus_|ssurgo_|dtb_|r_horizon|sedimentary|wetland|ilr_|topo_|elev|ultramafic|carbonate"; ph_pat <- "doy"; bas_ok <- .s06_basal_mask(df)

  eval_pool <- function(cols, domain_tag) {
    rows <- list()
    for (cl in cols) {
      v <- suppressWarnings(as.numeric(df[[cl]]))
      mask_dom <- if (domain_tag == "ecological" && grepl(ed_pat, cl, ignore.case = TRUE)) ed_ok else if (domain_tag == "ecological" && grepl(ph_pat, cl, ignore.case = TRUE)) anth_ok else if (domain_tag == "morphological" && !(cl %in% .S06_NON_BASAL_TRAITS)) bas_ok else rep(TRUE, nrow(df))
      ok <- !is.na(lineage_vec) & mask_dom & is.finite(v)
      cnts <- table(factor(lineage_vec[ok], levels = valid_lin))
      if (any(cnts < 4L) || stats::sd(v[ok]) <= 1e-6) next
      kw <- tryCatch(stats::kruskal.test(v[ok] ~ factor(lineage_vec[ok])), error = function(e) NULL)
      if (is.null(kw) || !is.finite(kw$statistic)) next
      N_ok <- sum(ok); G_ok <- length(valid_lin)
      eta_h <- max(0.0, (as.numeric(kw$statistic) - G_ok + 1.0) / max(1.0, N_ok - G_ok))
      rows[[length(rows) + 1L]] <- data.frame(axis = cl, label = .pretty_s06_axis_label(cl), domain = domain_tag, n_obs = N_ok, kw_h = round(as.numeric(kw$statistic), 2), p_val = as.numeric(kw$p.value), eta2_h = round(eta_h, 4), stringsAsFactors = FALSE)
    }
    if (length(rows) == 0L) return(data.frame())
    rdf <- do.call(rbind, rows); rdf$q_val <- stats::p.adjust(rdf$p_val, method = "BH")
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
        v_old <- suppressWarnings(as.numeric(df[[sc]])); ok_p <- !is.na(lineage_vec) & is.finite(v_new) & is.finite(v_old)
        if (sum(ok_p) < 6L) return(0.0)
        r <- suppressWarnings(stats::cor(v_new[ok_p], v_old[ok_p], method = "spearman")); if (is.finite(r)) abs(r) else 0.0
      }, numeric(1L))
      if (all(cors <= max_cor)) sel <- c(sel, cl)
    }
    sel
  }

  eco_df <- eval_pool(cand_eco, "ecological")
  sig_eco <- if (nrow(eco_df) > 0L) eco_df[is.finite(eco_df$q_val) & eco_df$q_val < 0.05 & eco_df$eta2_h > 0.0, , drop = FALSE] else data.frame()
  if (nrow(sig_eco) >= 2L) {
    sub_sig <- sig_eco[grepl(ed_pat, sig_eco$axis, ignore.case = TRUE), , drop = FALSE]
    clm_sig <- sig_eco[!grepl(ed_pat, sig_eco$axis, ignore.case = TRUE), , drop = FALSE]
    if (nrow(sub_sig) >= 1L && nrow(clm_sig) >= 1L) {
      top_s <- sub_sig$axis[1L]; vs <- suppressWarnings(as.numeric(df[[top_s]]))
      for (ca in clm_sig$axis) {
        vc <- suppressWarnings(as.numeric(df[[ca]])); ok_sc <- !is.na(lineage_vec) & is.finite(vs) & is.finite(vc)
        rc <- if (sum(ok_sc) >= 6L) suppressWarnings(stats::cor(vs[ok_sc], vc[ok_sc], method = "spearman")) else 0.0
        if (!is.finite(rc) || abs(rc) <= max_cor) {
          pair_ax <- if (sub_sig$eta2_h[1L] >= clm_sig$eta2_h[clm_sig$axis == ca][1L]) c(top_s, ca) else c(ca, top_s)
          return(list(axes = pair_ax, source = "ecological_significant", stats_df = eco_df))
        }
      }
    }
  }
  sel_eco <- pick_non_collinear(eco_df, sig_only = TRUE)
  if (length(sel_eco) >= 2L) return(list(axes = sel_eco, source = "ecological_significant", stats_df = eco_df))

  morph_cands <- if (is.data.frame(key_df) && nrow(key_df) > 0L && "trait_name" %in% names(key_df)) intersect(as.character(key_df$trait_name), names(df)) else intersect(c("aspect_ratio", "solidity", "dissection_index", "petiole_to_blade_ratio", "basal_cordate_index", "margin_serration_index", "sinus_indentation_ratio", "base_angle_deg", "apex_angle_deg", "phyllary_tip_melanism_l", "log1p_capitulum_count"), names(df))
  morph_df <- eval_pool(morph_cands, "morphological"); comb_df <- rbind(eco_df, morph_df)
  if (length(sel_eco) == 1L) {
    sel_m <- setdiff(pick_non_collinear(morph_df, sig_only = FALSE), sel_eco)
    if (length(sel_m) >= 1L) return(list(axes = c(sel_eco[1L], sel_m[1L]), source = "mixed_eco_morph_fallback", stats_df = comb_df))
  }
  sel_m2 <- pick_non_collinear(morph_df, sig_only = FALSE)
  if (length(sel_m2) >= 2L) return(list(axes = sel_m2[1:2], source = "morphological_fallback", stats_df = comb_df))
  sel_e2 <- pick_non_collinear(eco_df, sig_only = FALSE)
  list(axes = sel_e2, source = if (length(sel_e2) >= 2L) "ecological_nonsig_fallback" else "none", stats_df = comb_df)
}

.load_stage06_genomic_context <- function(df, src_dir = "") {
  ctx <- list(tier = "Tier_4_Cytology_Gap", counts = list(n_focal_nextrad_pass = 0L, n_focal_hybseq = 0L, n_focal_its = 0L, n_focal_cpdna = 0L, n_focal_waxy = 0L, n_focal_bold = 0L), gdi_df = data.frame(), polarizing_sister = "", reported_cytotypes = "")
  bases <- if (nzchar(src_dir)) unique(c(src_dir, file.path(dirname(src_dir), "02_complex_triage"), file.path(dirname(src_dir), "03_intraspecific_clean"), file.path(dirname(src_dir), "05_monographer_gold_audit"))) else character(0)
  cand_dirs <- unique(Filter(function(d) nzchar(d) && dir.exists(d), unlist(lapply(bases, function(b) c(file.path(b, "outputs", "genomics"), file.path(b, "outputs", "reports"))))))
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

.build_panel_d_genomic_cytology <- function(df, lineage_vec, valid_lin, pal_cols, focal_taxon, src_dir = "", panel_pfx = "E.") {
  gctx <- .load_stage06_genomic_context(df, src_dir = src_dir)
  tier_lbl <- gctx$tier
  cyto_note <- if (nzchar(gctx$reported_cytotypes)) paste0("Cytotypes: ", gctx$reported_cytotypes) else "Cytotypes: Unassigned"
  gd <- gctx$gdi_df
  if (is.data.frame(gd) && nrow(gd) > 0L && "taxon" %in% names(gd) && nzchar(trimws(as.character(focal_taxon)))) {
    foc_lo <- tolower(gsub("_+", " ", trimws(as.character(focal_taxon))))
    tx_lo <- tolower(gsub("_+", " ", trimws(as.character(gd$taxon))))
    gd <- gd[tx_lo == foc_lo | startsWith(tx_lo, paste0(foc_lo, " ")), , drop = FALSE]
  }
  if (grepl("Tier_1", tier_lbl) && is.data.frame(gd) && nrow(gd) > 0L && "taxon" %in% names(gd) && "coalescent_gdi" %in% names(gd)) {
    gd$gdi_num <- suppressWarnings(as.numeric(gd$coalescent_gdi))
    gd$ci_lo <- if ("gdi_ci_low" %in% names(gd)) suppressWarnings(as.numeric(gd$gdi_ci_low)) else gd$gdi_num
    gd$ci_hi <- if ("gdi_ci_high" %in% names(gd)) suppressWarnings(as.numeric(gd$gdi_ci_high)) else gd$gdi_num
    gd$n_bio <- if ("n_samples" %in% names(gd)) suppressWarnings(as.integer(gd$n_samples)) else NA_integer_
    gd$cls <- if ("gdi_classification" %in% names(gd)) as.character(gd$gdi_classification) else ""
    gd$is_det <- is.finite(gd$gdi_num) & !grepl("Undetermined", gd$cls, ignore.case = TRUE)
    gd <- gd[order(-gd$is_det, -ifelse(is.finite(gd$gdi_num), gd$gdi_num, -1), gd$taxon), , drop = FALSE]
    gd <- gd[seq_len(min(nrow(gd), 8L)), , drop = FALSE]
    gd$key <- paste0(gd$taxon, "_", seq_len(nrow(gd))); gd$key <- factor(gd$key, levels = rev(gd$key))
    lbl_map_d <- stats::setNames(lapply(seq_len(nrow(gd)), function(i) {
      tx_i <- trimws(as.character(gd$taxon[i]))
      cnt_s <- if (is.finite(gd$n_bio[i])) sprintf(" (n=%d)", gd$n_bio[i]) else ""
      if (grepl("^Packera[[:space:]_]+sp\\.?[[:space:]_]+nov\\.?[[:space:]_]+", tx_i, ignore.case = TRUE)) {
        id_t <- sub("^Packera[[:space:]_]+sp\\.?[[:space:]_]+nov\\.?[[:space:]_]+", "", tx_i, ignore.case = TRUE)
        return(format_icn_title_expr("", "P. sp. nov.", sprintf(" [%s]%s", id_t, cnt_s), bold_all = FALSE))
      }
      format_icn_title_expr("", abbreviate_icn_taxon(tx_i, abbreviate_genus = TRUE), cnt_s, bold_all = FALSE)
    }), as.character(gd$key))
    is_bud_d <- gd$is_det & grepl("Budding|Bottleneck", gd$cls, ignore.case = TRUE)
    is_sym_d <- gd$is_det & !is_bud_d & (gd$gdi_num >= 0.70)
    gd$status_tag <- ifelse(!gd$is_det, "Pending", ifelse(is_bud_d, "Budding", ifelse(is_sym_d, "Distinct", ifelse(gd$gdi_num < 0.20, "Conspecific", "Ambiguous"))))
    st_pal <- c("Distinct" = "#009E73", "Budding" = "#0072B2", "Ambiguous" = "#B45309", "Conspecific" = "#D55E00", "Pending" = "#64748B")
    det_df <- gd[gd$is_det, , drop = FALSE]; und_df <- gd[!gd$is_det, , drop = FALSE]
    p_d <- ggplot2::ggplot(gd, ggplot2::aes(y = .data$key)) +
      ggplot2::annotate("rect", xmin = 0.0, xmax = 0.20, ymin = -Inf, ymax = Inf, fill = "#FEE2E2", alpha = 0.34) +
      ggplot2::annotate("rect", xmin = 0.20, xmax = 0.70, ymin = -Inf, ymax = Inf, fill = "#FEF3C7", alpha = 0.26) +
      ggplot2::annotate("rect", xmin = 0.70, xmax = 1.05, ymin = -Inf, ymax = Inf, fill = "#DCFCE7", alpha = 0.34) +
      ggplot2::geom_vline(xintercept = c(0.20, 0.70), linetype = "dashed", color = c("#DC2626", "#059669"), linewidth = 0.6) +
      ggplot2::annotate("text", x = c(0.10, 0.45, 0.87), y = Inf, label = c("Conspecific", "Ambiguous", "Distinct"), vjust = 1.35, size = 2.55, fontface = "bold", color = c("#991B1B", "#92400E", "#065F46"))
    if (nrow(det_df) > 0L) {
      ci_ok <- det_df[is.finite(det_df$ci_lo) & is.finite(det_df$ci_hi), , drop = FALSE]
      if (nrow(ci_ok) > 0L) p_d <- p_d + ggplot2::geom_errorbar(data = ci_ok, ggplot2::aes(xmin = .data$ci_lo, xmax = .data$ci_hi, color = .data$status_tag), orientation = "y", width = 0.22, linewidth = 0.85, show.legend = FALSE)
      p_d <- p_d + ggplot2::geom_point(data = det_df, ggplot2::aes(x = .data$gdi_num, color = .data$status_tag), shape = 21L, fill = "white", size = 3.0, stroke = 1.25, show.legend = FALSE) +
        ggplot2::geom_label(data = det_df, ggplot2::aes(x = pmax(.data$gdi_num, .data$ci_hi, na.rm = TRUE) + 0.03, label = sprintf("%.2f", .data$gdi_num)), hjust = 0, size = 2.65, fontface = "bold", color = "#0F172A", fill = grDevices::adjustcolor("white", alpha.f = 0.86), linewidth = 0, label.padding = grid::unit(0.06, "lines"), show.legend = FALSE)
    }
    if (nrow(und_df) > 0L) p_d <- p_d + ggplot2::geom_label(data = und_df, ggplot2::aes(x = 0.03, label = "Pending n \u2265 2"), hjust = 0, size = 2.55, color = "#475569", fill = "#F8FAFC", linewidth = 0.25)
    s_note <- if (nrow(gd) == 1L && nzchar(gctx$polarizing_sister)) sprintf("Species-level gdi vs. %s (95%% CI) | %s", abbreviate_icn_taxon(gctx$polarizing_sister, abbreviate_genus = TRUE), cyto_note) else sprintf("Coalescent gdi (95%% CI) | %s", cyto_note)
    return(p_d + ggplot2::scale_color_manual(values = st_pal, guide = "none") +
      ggplot2::scale_y_discrete(limits = levels(gd$key), labels = function(k) unlist(lbl_map_d[as.character(k)]), expand = ggplot2::expansion(add = c(0.6, 1.0))) +
      ggplot2::scale_x_continuous(limits = c(0.0, 1.05), breaks = seq(0, 1, by = 0.2), expand = c(0, 0)) +
      ggplot2::labs(title = sprintf("%s Genomic & Cytological Support (Tier 1 NextRAD)", panel_pfx), subtitle = s_note, x = "Genealogical Divergence Index (gdi)", y = NULL) +
      .open_theme_s06(base_size = 10.4))
  }

  cnt <- gctx$counts
  loc_df <- data.frame(
    Stream = factor(c("NextRAD", "Hyb-Seq", "ITS/ETS", "cpDNA", "waxy", "BOLD"), levels = c("BOLD", "waxy", "cpDNA", "ITS/ETS", "Hyb-Seq", "NextRAD")),
    Count = as.integer(c(cnt$n_focal_nextrad_pass %||% 0L, cnt$n_focal_hybseq %||% 0L, cnt$n_focal_its %||% 0L, cnt$n_focal_cpdna %||% 0L, cnt$n_focal_waxy %||% 0L, cnt$n_focal_bold %||% 0L)),
    stringsAsFactors = FALSE
  )
  pl_v <- if ("voucher_ploidy_level" %in% names(df)) suppressWarnings(as.integer(df$voucher_ploidy_level)) else rep(NA_integer_, nrow(df))
  n_pl_v <- if (any(!is.na(lineage_vec))) sum(is.finite(pl_v) & !is.na(lineage_vec)) else sum(is.finite(pl_v))
  tier_short <- gsub("_", " ", tier_lbl)
  sub_expr <- if (nzchar(gctx$polarizing_sister) && exists("format_icn_title_expr", mode = "function")) {
    format_icn_title_expr(sprintf("%s | %s (n=%d) | Sister: ", tier_short, cyto_note, n_pl_v), abbreviate_icn_taxon(gctx$polarizing_sister, abbreviate_genus = TRUE), "", bold_all = FALSE)
  } else sprintf("%s | %s (cytovouchers = %d)", tier_short, cyto_note, n_pl_v)

  ggplot2::ggplot(loc_df, ggplot2::aes(x = .data$Count, y = .data$Stream)) +
    ggplot2::geom_col(fill = "#0072B2", alpha = 0.28, color = "#0072B2", linewidth = 0.65, width = 0.58) +
    ggplot2::geom_text(ggplot2::aes(label = as.character(.data$Count)), hjust = -0.35, size = 3.05, fontface = "bold", color = "#0F172A") +
    ggplot2::scale_x_continuous(breaks = .int_breaks_s06, expand = ggplot2::expansion(mult = c(0.0, 0.22))) +
    ggplot2::labs(title = sprintf("%s Genomic & Cytological Support", panel_pfx), subtitle = sub_expr, x = "Available Focal Sequence Records", y = NULL) +
    .open_theme_s06(base_size = 10.4)
}

if (!exists("%||%", mode = "function") && file.exists("plantmatics/core/r_bridge/db_r_common_utils.R")) source("plantmatics/core/r_bridge/db_r_common_utils.R")

render_lineage_diagnosability_png <- function(
  df, lineage_vec, oof_res, key_df, focal_taxon, out_png,
  sep_axes_res = NULL, src_dir = ""
) {
  if (!requireNamespace("ggplot2", quietly = TRUE) || !exists("save_packera_png_300", mode = "function")) return(invisible(NULL))
  valid_lin <- sort(unique(stats::na.omit(lineage_vec)))
  if (length(valid_lin) < 2L || !isTRUE(oof_res$available)) {
    if (exists("render_single_lineage_cohesion_png", mode = "function")) return(render_single_lineage_cohesion_png(df, focal_taxon, out_png, src_dir = src_dir))
    return(invisible(NULL))
  }
  G <- length(valid_lin)
  pal_cols <- if (exists("TOL_OKABE_24")) unname(TOL_OKABE_24[seq_along(valid_lin)]) else c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00")[((seq_along(valid_lin) - 1L) %% 5L) + 1L]
  names(pal_cols) <- valid_lin
  shp_vals <- stats::setNames(c(0L, 1L, 2L, 5L, 6L)[((seq_along(valid_lin) - 1L) %% 5L) + 1L], valid_lin)
  lin_clean_fn <- function(v) sub("^([A-Za-z]+)[[:space:]]+\\1([[:space:]]|$)", "\\1\\2", gsub("_", " ", as.character(v)), ignore.case = TRUE)
  g_leg <- ggplot2::guide_legend(nrow = if (G >= 4L) 2L else 1L, byrow = TRUE)

  p_map <- .build_stage06_map_panel_gg(df, lineage_vec, valid_lin, pal_cols, shp_vals, title_txt = "A. Geographic Range & Candidate Lineages")

  bas_m_fig <- .s06_basal_mask(df)
  co_bad_fig <- if ("is_contour_outlier" %in% names(df)) (!is.na(df$is_contour_outlier) & as.logical(df$is_contour_outlier) & !(if ("is_type_specimen" %in% names(df)) (!is.na(df$is_type_specimen) & as.logical(df$is_type_specimen)) else rep(FALSE, nrow(df)))) else rep(FALSE, nrow(df))
  ok_a1 <- !is.na(lineage_vec) & bas_m_fig & !co_bad_fig & is.finite(oof_res$cv1)
  if (G == 2L) {
    df_a <- data.frame(cv1 = oof_res$cv1[ok_a1], lineage = factor(lineage_vec[ok_a1], levels = valid_lin))
    med_a <- stats::aggregate(cv1 ~ lineage, data = df_a, FUN = stats::median)
    iqr_c <- max(stats::IQR(df_a$cv1, na.rm = TRUE), 1.4826 * stats::mad(df_a$cv1, constant = 1.0, na.rm = TRUE), 0.5)
    q_c <- as.numeric(stats::quantile(df_a$cv1, c(0.01, 0.99), na.rm = TRUE))
    lo_b <- min(q_c[1L] - 1.5 * iqr_c, min(med_a$cv1) - 3.0 * iqr_c)
    hi_b <- max(q_c[2L] + 1.5 * iqr_c, max(med_a$cv1) + 3.0 * iqr_c)
    in_b <- df_a$cv1 >= lo_b & df_a$cv1 <= hi_b
    n_clip_cv <- sum(!in_b)
    df_a_plot <- if (n_clip_cv > 0L && sum(in_b) >= 6L) df_a[in_b, , drop = FALSE] else df_a
    clip_sfx <- if (n_clip_cv > 0L && sum(in_b) >= 6L) sprintf(" | %d outlier%s clipped", n_clip_cv, ifelse(n_clip_cv == 1L, "", "s")) else ""
    p1 <- ggplot2::ggplot(df_a_plot, ggplot2::aes(x = .data$cv1, color = .data$lineage, fill = .data$lineage)) +
      ggplot2::geom_hline(yintercept = 0.0, color = "#CBD5E1", linewidth = 0.45) +
      ggplot2::geom_density(alpha = 0.16, linewidth = 0.95) +
      ggplot2::geom_vline(data = med_a, ggplot2::aes(xintercept = .data$cv1, color = .data$lineage), linetype = "dashed", linewidth = 0.65, show.legend = FALSE) +
      ggplot2::geom_point(ggplot2::aes(y = -0.025 - 0.032 * as.numeric(.data$lineage), shape = .data$lineage), size = 1.9, stroke = 0.78, alpha = 0.80, position = ggplot2::position_jitter(height = 0.008, width = 0.0, seed = 42L)) +
      ggplot2::scale_color_manual(values = pal_cols, labels = lin_clean_fn, name = "Candidate Lineage") +
      ggplot2::scale_fill_manual(values = pal_cols, labels = lin_clean_fn, name = "Candidate Lineage") +
      ggplot2::scale_shape_manual(values = shp_vals, labels = lin_clean_fn, name = "Candidate Lineage") +
      ggplot2::scale_y_continuous(breaks = function(lim) { b <- pretty(lim); b[b >= 0] }) +
      ggplot2::labs(title = "B. Supervised Morphospace", subtitle = sprintf("1D CV1 (G = 2) | Spatially blocked OOF = %.1f%%%s", 100.0 * oof_res$global_oof_acc, clip_sfx), x = "Canonical Variate 1 (CV1, 100% axis)", y = "Kernel Density") +
      .open_theme_s06(base_size = 10.4)
  } else {
    ok_a2 <- ok_a1 & is.finite(oof_res$cv2)
    df_a <- data.frame(cv1 = oof_res$cv1[ok_a2], cv2 = oof_res$cv2[ok_a2], lineage = factor(lineage_vec[ok_a2], levels = valid_lin))
    .cv_in_bounds <- function(v, grp) {
      med_g <- tapply(v, grp, stats::median, na.rm = TRUE)
      iqr_v <- max(stats::IQR(v, na.rm = TRUE), 1.4826 * stats::mad(v, constant = 1.0, na.rm = TRUE), 0.5)
      q_v <- as.numeric(stats::quantile(v, c(0.01, 0.99), na.rm = TRUE))
      lo_v <- min(q_v[1L] - 1.5 * iqr_v, min(med_g, na.rm = TRUE) - 3.0 * iqr_v)
      hi_v <- max(q_v[2L] + 1.5 * iqr_v, max(med_g, na.rm = TRUE) + 3.0 * iqr_v)
      v >= lo_v & v <= hi_v
    }
    in_b2 <- if (nrow(df_a) >= 8L) (.cv_in_bounds(df_a$cv1, df_a$lineage) & .cv_in_bounds(df_a$cv2, df_a$lineage)) else rep(TRUE, nrow(df_a))
    n_clip_cv <- sum(!in_b2)
    df_a_plot <- if (n_clip_cv > 0L && sum(in_b2) >= 6L) df_a[in_b2, , drop = FALSE] else df_a
    clip_sfx <- if (n_clip_cv > 0L && sum(in_b2) >= 6L) sprintf(" | %d outlier%s clipped", n_clip_cv, ifelse(n_clip_cv == 1L, "", "s")) else ""
    p1 <- ggplot2::ggplot(df_a_plot, ggplot2::aes(x = .data$cv1, y = .data$cv2, color = .data$lineage, shape = .data$lineage)) +
      ggplot2::geom_point(size = 2.0, stroke = 0.8, alpha = 0.85) +
      ggplot2::stat_ellipse(level = 0.75, linewidth = 0.75, linetype = "dashed") +
      ggplot2::scale_color_manual(values = pal_cols, labels = lin_clean_fn, name = "Candidate Lineage") +
      ggplot2::scale_shape_manual(values = shp_vals, labels = lin_clean_fn, name = "Candidate Lineage") +
      ggplot2::guides(color = g_leg, shape = g_leg) +
      ggplot2::labs(title = "B. Supervised Morphospace", subtitle = sprintf("Spatially blocked OOF = %.1f%%\nDashed = 75%% contour%s", 100.0 * oof_res$global_oof_acc, clip_sfx), x = "Canonical Variate 1 (CV1)", y = "Canonical Variate 2 (CV2)") +
      .open_theme_s06(base_size = 10.4)
  }

  if (is.null(sep_axes_res)) sep_axes_res <- select_stage06_separating_eco_axes(df, lineage_vec, key_df = key_df)
  ax <- sep_axes_res$axes; p2 <- NULL
  if (length(ax) >= 2L && all(ax[1:2] %in% names(df))) {
    st_b <- sep_axes_res$stats_df; m_ax <- if (is.data.frame(st_b) && "domain" %in% names(st_b)) st_b$axis[st_b$domain == "morphological"] else character(0)
    xv <- suppressWarnings(as.numeric(df[[ax[1L]]])); if ((ax[1L] %in% m_ax) && !(ax[1L] %in% .S06_NON_BASAL_TRAITS)) xv[!bas_m_fig] <- NA_real_
    yv <- suppressWarnings(as.numeric(df[[ax[2L]]])); if ((ax[2L] %in% m_ax) && !(ax[2L] %in% .S06_NON_BASAL_TRAITS)) yv[!bas_m_fig] <- NA_real_
    ok_b <- !is.na(lineage_vec) & is.finite(xv) & is.finite(yv)
    if (sum(ok_b) >= 8L) {
      r1 <- st_b[st_b$axis == ax[1L], , drop = FALSE]; r2 <- st_b[st_b$axis == ax[2L], , drop = FALSE]
      e1 <- if (nrow(r1) >= 1L) sprintf("\u03b7\u00b2 = %.2f", r1$eta2_h[1L]) else ""
      e2 <- if (nrow(r2) >= 1L) sprintf("\u03b7\u00b2 = %.2f", r2$eta2_h[1L]) else ""
      b_title <- if (sep_axes_res$source == "ecological_significant") "C. Ecological & Phenological Partitioning" else if (sep_axes_res$source == "mixed_eco_morph_fallback") "C. Ecological & Morphological Axes" else if (sep_axes_res$source == "morphological_fallback") "C. Morphological Axes (No Sig. Eco. Split)" else "C. Ecological Gradient (BH q \u2265 0.05)"
      df_b <- data.frame(x_ax = xv[ok_b], y_ax = yv[ok_b], lineage = factor(lineage_vec[ok_b], levels = valid_lin))
      p2 <- ggplot2::ggplot()
      for (g_nm in names(sort(table(df_b$lineage), decreasing = TRUE))) {
        sb <- df_b[as.character(df_b$lineage) == g_nm, , drop = FALSE]; is_mj <- nrow(sb) > 350L
        p2 <- p2 + ggplot2::geom_point(data = sb, ggplot2::aes(x = .data$x_ax, y = .data$y_ax, color = .data$lineage, shape = .data$lineage), size = if (is_mj) 1.55 else 2.25, stroke = if (is_mj) 0.58 else 0.92, alpha = if (is_mj) 0.36 else 0.90, fill = NA)
      }
      p2 <- p2 + ggplot2::scale_color_manual(values = pal_cols, guide = "none") + ggplot2::scale_shape_manual(values = shp_vals, guide = "none") +
        ggplot2::labs(title = b_title, subtitle = sprintf("X: %s (%s)\nY: %s (%s)", .pretty_s06_axis_label(ax[1L]), e1, .pretty_s06_axis_label(ax[2L]), e2), x = .pretty_s06_axis_label(ax[1L]), y = .pretty_s06_axis_label(ax[2L])) +
        .open_theme_s06(base_size = 10.4)
    }
  }
  if (is.null(p2)) p2 <- empty_packera_panel_gg("C. Ecological & Phenological Partitioning", "Insufficient finite ecological or trait coverage\nfor bivariate partitioning panel.", base_size = 10.4, text_size = 3.4)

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
        tr_lbl <- sprintf("%s (\u03b7\u00b2 = %.2f%s)", .pretty_s06_axis_label(tr), as.numeric(top_k$eta_sq[ri]), star_tok)
        for (gl in valid_lin) {
          zg <- zv[ok_t & lineage_vec == gl]; if (length(zg) < 2L) next
          qs <- as.numeric(stats::quantile(zg, c(0.25, 0.50, 0.75), na.rm = TRUE))
          c_rows[[length(c_rows) + 1L]] <- data.frame(trait = tr_lbl, lineage = gl, q25 = qs[1L], med = qs[2L], q75 = qs[3L], stringsAsFactors = FALSE)
        }
      }
      if (length(c_rows) > 0L) {
        df_c <- do.call(rbind, c_rows)
        df_c$trait <- factor(df_c$trait, levels = rev(unique(df_c$trait))); df_c$lineage <- factor(df_c$lineage, levels = valid_lin)
        p3 <- ggplot2::ggplot(df_c, ggplot2::aes(y = .data$trait, x = .data$med, color = .data$lineage, shape = .data$lineage)) +
          ggplot2::geom_vline(xintercept = 0.0, linetype = "dotted", color = "#888888", linewidth = 0.5) +
          ggplot2::geom_errorbar(ggplot2::aes(xmin = .data$q25, xmax = .data$q75), orientation = "y", width = 0.22, linewidth = 0.85, position = ggplot2::position_dodge(width = 0.45)) +
          ggplot2::geom_point(size = 2.5, stroke = 0.95, position = ggplot2::position_dodge(width = 0.45)) +
          ggplot2::scale_color_manual(values = pal_cols, guide = "none") + ggplot2::scale_shape_manual(values = shp_vals, guide = "none") +
          ggplot2::labs(title = "D. Top Ranked Herbarium Key Characters", subtitle = "Robust z-score median & IQR (* = non-overlapping IQR)", x = "Standardized Trait Offset (Robust Z)", y = NULL) +
          .open_theme_s06(base_size = 10.4)
      }
    }
  }
  if (is.null(p3)) p3 <- empty_packera_panel_gg("D. Top Ranked Herbarium Key Characters", "Zero key traits met coverage threshold.", base_size = 10.4, text_size = 3.4)

  p4 <- .build_panel_d_genomic_cytology(df, lineage_vec, valid_lin, pal_cols, focal_taxon, src_dir = src_dir, panel_pfx = "E.")
  main_ttl <- if (exists("format_icn_title_expr", mode = "function")) format_icn_title_expr("Candidate Lineage Diagnosability: ", focal_taxon, sprintf(" (G = %d)", G), bold_all = TRUE) else sprintf("Candidate Lineage Diagnosability: %s (G = %d)", focal_taxon, G)
  if (requireNamespace("patchwork", quietly = TRUE)) {
    top_r <- (p_map | p1 | p2) + patchwork::plot_layout(widths = c(1.06, 1.0, 1.0))
    bot_r <- (p3 | p4) + patchwork::plot_layout(widths = c(1.08, 1.0))
    comb <- (top_r / bot_r) + patchwork::plot_layout(heights = c(1.06, 0.96), guides = "collect") +
      patchwork::plot_annotation(title = main_ttl, theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.4, color = "#0F172A"))) &
      ggplot2::theme(legend.position = "bottom", legend.text = ggplot2::element_text(size = 9.4, margin = ggplot2::margin(r = 8)))
    save_packera_png_300(comb, out_png, width = 16.0, height = 10.8, dpi = 300L)
    p3_c <- p3 + ggplot2::labs(title = "C. Top Ranked Herbarium Key Characters")
    comb_morph <- ((p_map | p1) / p3_c) + patchwork::plot_layout(heights = c(1.05, 0.95), guides = "collect") +
      patchwork::plot_annotation(title = main_ttl, theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13.4, color = "#0F172A"))) &
      ggplot2::theme(legend.position = "bottom", legend.text = ggplot2::element_text(size = 9.4, margin = ggplot2::margin(r = 8)))
    save_packera_png_300(comb_morph, file.path(dirname(out_png), "fig_stage6a_pure_morphology_diagnosability.png"), width = 11.5, height = 9.8, dpi = 300L)
  } else save_packera_png_300(p1, out_png, width = 7.5, height = 5.6, dpi = 300L)
  invisible(sep_axes_res)
}
