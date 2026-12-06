if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: scripts/morphometrics/dissect_zone_and_harmonics.R
# Positional basal/cauline zone partitioning, routing, and EFA harmonic calibration
# ==============================================================================

compute_polygon_area_perim_pure <- function(coo) {
  if (is.null(coo) || !is.matrix(coo) || ncol(coo) < 2L || nrow(coo) < 3L) {
    return(list(area = NA_real_, perim = NA_real_, circularity = NA_real_, solidity = NA_real_))
  }
  x <- as.numeric(coo[, 1L]); y <- as.numeric(coo[, 2L])
  if (any(!is.finite(x)) || any(!is.finite(y))) {
    return(list(area = NA_real_, perim = NA_real_, circularity = NA_real_, solidity = NA_real_))
  }
  xn <- c(x[-1L], x[1L]); yn <- c(y[-1L], y[1L])
  area <- 0.5 * abs(sum(x * yn - xn * y))
  perim <- sum(sqrt((xn - x)^2 + (yn - y)^2))
  circ <- if (is.finite(perim) && perim > 1e-8 && is.finite(area) && area > 0) {
    min(1.0, (4.0 * pi * area) / (perim^2))
  } else {
    NA_real_
  }
  sol <- NA_real_
  if (is.finite(area) && area > 1e-8) {
    ch <- tryCatch(grDevices::chull(x, y), error = function(e) integer(0))
    if (length(ch) >= 3L) {
      hx <- x[ch]; hy <- y[ch]
      ha <- 0.5 * abs(sum(hx * c(hy[-1L], hy[1L]) - c(hx[-1L], hx[1L]) * hy))
      if (is.finite(ha) && ha > 1e-8) sol <- min(1.0, area / ha)
    }
  }
  list(area = area, perim = perim, circularity = circ, solidity = sol)
}

compute_dissection_index_from_coo <- function(coo = NULL, area_val = NULL, perim_val = NULL) {
  a <- if (!is.null(area_val) && length(area_val) == 1L) suppressWarnings(as.numeric(area_val)) else NA_real_
  p <- if (!is.null(perim_val) && length(perim_val) == 1L) suppressWarnings(as.numeric(perim_val)) else NA_real_
  if ((!is.finite(a) || a <= 1e-8 || !is.finite(p) || p <= 1e-8) && !is.null(coo)) {
    gp <- compute_polygon_area_perim_pure(coo)
    a <- gp$area; p <- gp$perim
  }
  if (!is.finite(a) || a <= 1e-8 || !is.finite(p) || p <= 1e-8) return(NA_real_)
  round(max(1.0, p / (2.0 * sqrt(pi * a))), 4)
}

classify_and_partition_leaf_zones <- function(
  fac_df,
  min_cy_plant = 0.40,
  min_cy_sheet = 0.42,
  fallback_band = 0.15
) {
  if (is.null(fac_df) || nrow(fac_df) == 0L) return(fac_df)
  n <- nrow(fac_df)
  if (!("plant_individual_id" %in% names(fac_df))) fac_df$plant_individual_id <- 0L
  fac_df$plant_individual_id <- ifelse(
    is.na(fac_df$plant_individual_id),
    0L,
    suppressWarnings(as.integer(fac_df$plant_individual_id))
  )
  fac_df$plant_individual_id[is.na(fac_df$plant_individual_id)] <- 0L

  raw_zone <- if ("leaf_zone" %in% names(fac_df)) tolower(trimws(as.character(fac_df$leaf_zone))) else rep(NA_character_, n)
  raw_zone[!(raw_zone %in% c("basal", "cauline"))] <- NA_character_
  zone_conf <- if ("leaf_zone_confidence" %in% names(fac_df)) suppressWarnings(as.numeric(fac_df$leaf_zone_confidence)) else rep(NA_real_, n)
  d_crown <- if ("dist_from_crown_norm" %in% names(fac_df)) suppressWarnings(as.numeric(fac_df$dist_from_crown_norm)) else rep(NA_real_, n)
  cy_p <- if ("cy_rel_plant_bbox" %in% names(fac_df)) suppressWarnings(as.numeric(fac_df$cy_rel_plant_bbox)) else rep(NA_real_, n)
  cy_s <- if ("cy_rel_sheet" %in% names(fac_df)) suppressWarnings(as.numeric(fac_df$cy_rel_sheet)) else rep(NA_real_, n)

  leaf_zone <- raw_zone
  is_fallback_vec <- rep(FALSE, n)
  is_caul_only_vec <- rep(FALSE, n)
  grp_keys <- paste0(trimws(as.character(fac_df$catalogNumber)), "__", fac_df$plant_individual_id)
  idx_by_grp <- split(seq_len(n), grp_keys)

  for (g_idx in idx_by_grp) {
    lam_ok <- g_idx
    if (length(lam_ok) == 0L) next
    all_explicit_cauline <- all(!is.na(raw_zone[lam_ok]) & raw_zone[lam_ok] == "cauline")

    for (ii in g_idx) {
      if (!is.na(leaf_zone[ii])) {
        if (!is.finite(zone_conf[ii])) zone_conf[ii] <- 0.90
        next
      }
      if (is.finite(d_crown[ii])) {
        s_b <- if (d_crown[ii] <= 0.18) 0.82 else if (d_crown[ii] > 0.24) 0.20 else 0.50
        if (d_crown[ii] > 0.18 && d_crown[ii] <= 0.24) {
          if (is.finite(cy_p[ii])) {
            s_b <- s_b + (if (cy_p[ii] >= min_cy_plant) 0.16 else -0.16)
          } else if (is.finite(cy_s[ii])) {
            s_b <- s_b + (if (cy_s[ii] >= min_cy_sheet) 0.16 else -0.16)
          }
        }
        p_b <- min(1.0, max(0.0, s_b))
        leaf_zone[ii] <- if (p_b >= 0.50) "basal" else "cauline"
        zone_conf[ii] <- round(max(0.55, abs(p_b - 0.50) * 2.0), 4)
      } else if (is.finite(cy_p[ii]) || is.finite(cy_s[ii])) {
        in_prim <- if (is.finite(cy_p[ii])) (cy_p[ii] >= min_cy_plant) else (cy_s[ii] >= min_cy_sheet)
        leaf_zone[ii] <- if (isTRUE(in_prim)) "basal" else "cauline"
        zone_conf[ii] <- if (is.finite(zone_conf[ii])) zone_conf[ii] else 0.80
      } else {
        leaf_zone[ii] <- "basal"
        zone_conf[ii] <- if (is.finite(zone_conf[ii])) zone_conf[ii] else 0.75
      }
    }

    has_basal <- any(leaf_zone[lam_ok] == "basal", na.rm = TRUE)
    if (!has_basal) {
      has_dc <- is.finite(d_crown[lam_ok])
      crown_verified_cauline_only <- any(has_dc) && (min(d_crown[lam_ok[has_dc]], na.rm = TRUE) > 0.28)
      if (all_explicit_cauline || crown_verified_cauline_only) {
        is_caul_only_vec[lam_ok] <- TRUE
        is_fallback_vec[lam_ok] <- TRUE
      } else {
        has_cy_p <- is.finite(cy_p[lam_ok])
        has_cy_s <- !has_cy_p & is.finite(cy_s[lam_ok])
        if (any(has_cy_p)) {
          c_max <- max(cy_p[lam_ok[has_cy_p]], na.rm = TRUE)
          fb_hit <- has_cy_p & (cy_p[lam_ok] >= (c_max - fallback_band))
        } else if (any(has_cy_s)) {
          c_max <- max(cy_s[lam_ok[has_cy_s]], na.rm = TRUE)
          fb_hit <- has_cy_s & (cy_s[lam_ok] >= (c_max - fallback_band))
        } else if (any(has_dc)) {
          d_min <- min(d_crown[lam_ok[has_dc]], na.rm = TRUE)
          fb_hit <- has_dc & (d_crown[lam_ok] <= (d_min + fallback_band))
        } else {
          fb_hit <- seq_along(lam_ok) == 1L
        }
        if (any(fb_hit)) {
          leaf_zone[lam_ok[fb_hit]] <- "basal"
          is_fallback_vec[lam_ok[fb_hit]] <- TRUE
        }
      }
    }
  }

  leaf_zone_routed <- ifelse(
    !is.na(leaf_zone) & leaf_zone == "basal" & (!is.finite(zone_conf) | zone_conf >= 0.65),
    "basal",
    ifelse(
      !is.na(leaf_zone) & leaf_zone == "cauline" & (!is.finite(zone_conf) | zone_conf >= 0.65),
      "cauline",
      "ambiguous_transitional"
    )
  )
  for (g_idx in idx_by_grp) {
    has_hi_basal <- any(leaf_zone_routed[g_idx] == "basal", na.rm = TRUE)
    bas_cand <- g_idx[!is.na(leaf_zone[g_idx]) & leaf_zone[g_idx] == "basal"]
    if (!has_hi_basal && length(bas_cand) > 0L && !all(is_caul_only_vec[g_idx])) {
      sc_c <- ifelse(is.finite(zone_conf[bas_cand]), zone_conf[bas_cand], 0.50)
      leaf_zone_routed[bas_cand[which.max(sc_c)]] <- "basal"
    }
  }

  fac_df$leaf_zone <- leaf_zone
  fac_df$leaf_zone_routed <- leaf_zone_routed
  fac_df$leaf_zone_confidence <- zone_conf
  fac_df$dist_from_crown_norm <- d_crown
  fac_df$is_basal_fallback <- is_fallback_vec
  fac_df$is_cauline_only_individual <- is_caul_only_vec
  fac_df
}

filter_basal_lamina_contours <- function(
  fac_df,
  coo_list,
  min_cy_plant = 0.40,
  min_cy_sheet = 0.42,
  fallback_band = 0.15,
  retain_cauline_tagged = FALSE
) {
  if (is.null(fac_df) || nrow(fac_df) == 0L || length(coo_list) == 0L) {
    return(list(fac_df = fac_df, coo_list = coo_list, stats = list()))
  }
  n <- nrow(fac_df)
  di_vec <- if ("dissection_index" %in% names(fac_df)) suppressWarnings(as.numeric(fac_df$dissection_index)) else rep(NA_real_, n)
  sol_vec <- if ("solidity" %in% names(fac_df)) suppressWarnings(as.numeric(fac_df$solidity)) else rep(NA_real_, n)
  circ_vec <- if ("circularity" %in% names(fac_df)) suppressWarnings(as.numeric(fac_df$circularity)) else rep(NA_real_, n)

  miss_geom <- which(!is.finite(di_vec) | !is.finite(sol_vec) | !is.finite(circ_vec))
  if (length(miss_geom) > 0L) {
    for (i in miss_geom) {
      gp <- compute_polygon_area_perim_pure(coo_list[[i]])
      if (!is.finite(sol_vec[i])) sol_vec[i] <- round(gp$solidity, 4)
      if (!is.finite(circ_vec[i])) circ_vec[i] <- round(gp$circularity, 4)
      if (!is.finite(di_vec[i])) di_vec[i] <- compute_dissection_index_from_coo(area_val = gp$area, perim_val = gp$perim)
    }
  }

  fac_df$solidity <- sol_vec
  fac_df$circularity <- circ_vec
  fac_df$dissection_index <- di_vec
  raw_dis <- if ("is_dissected" %in% names(fac_df)) as.logical(fac_df$is_dissected) else rep(NA, n)
  fac_df$is_dissected <- ifelse(
    !is.na(raw_dis),
    raw_dis | (is.finite(sol_vec) & sol_vec < 0.72),
    (is.finite(sol_vec) & sol_vec < 0.72)
  )

  fac_df <- classify_and_partition_leaf_zones(
    fac_df,
    min_cy_plant = min_cy_plant,
    min_cy_sheet = min_cy_sheet,
    fallback_band = fallback_band
  )
  is_fallback_vec <- as.logical(fac_df$is_basal_fallback)
  grp_keys <- paste0(trimws(as.character(fac_df$catalogNumber)), "__", fac_df$plant_individual_id)
  idx_by_grp <- split(seq_len(n), grp_keys)
  n_fb_individuals <- sum(vapply(idx_by_grp, function(g_idx) any(is_fallback_vec[g_idx] & !fac_df$is_cauline_only_individual[g_idx]), logical(1)))

  basal_keep <- (fac_df$leaf_zone == "basal") | is_fallback_vec
  for (g_idx in idx_by_grp) {
    if (!any(basal_keep[g_idx]) && length(g_idx) > 0L) {
      basal_keep[g_idx[1L]] <- TRUE
    }
  }
  if (!any(basal_keep)) basal_keep <- rep(TRUE, n)

  n_area_drop <- 0L
  n_caul_drop <- sum(!basal_keep)
  keep_mask <- if (isTRUE(retain_cauline_tagged)) rep(TRUE, n) else basal_keep

  if (n_caul_drop > 0L || n_fb_individuals > 0L) {
    message(sprintf(
      paste0(
        "Positional Homology & Basal Lamina Gate: classified %d / %d primary basal blades ",
        "(cauline-partitioned = %d; lowest-lamina fallback individuals = %d)."
      ),
      sum(basal_keep), n, n_caul_drop, n_fb_individuals
    ))
  }
  fac_sub <- fac_df[keep_mask, , drop = FALSE]
  coo_sub <- coo_list[keep_mask]
  rownames(fac_sub) <- names(coo_sub)
  list(
    fac_df = fac_sub,
    coo_list = coo_sub,
    stats = list(
      n_input = n,
      n_retained = sum(keep_mask),
      n_basal_retained = sum(basal_keep),
      n_cauline_excluded = n_caul_drop,
      n_subfloor_excluded = n_area_drop,
      n_fallback_individuals = n_fb_individuals
    )
  )
}

.step03_ect_valid_leaf_mask <- function(df) {
  n_l <- if (is.null(df)) 0L else nrow(df)
  if (n_l == 0L) return(logical(0))
  ect_ok <- if ("ect_qc_pass" %in% names(df)) {
    !(tolower(trimws(as.character(df$ect_qc_pass))) %in% c("0", "0.0", "false", "f", "no", ""))
  } else rep(FALSE, n_l)
  if ("n_lamina_components" %in% names(df)) {
    nlc <- suppressWarnings(as.integer(df$n_lamina_components))
    ect_ok <- ect_ok | (!is.na(nlc) & nlc > 1L)
  }
  if ("qc_flag_reason" %in% names(df)) {
    qfr <- toupper(trimws(as.character(df$qc_flag_reason)))
    ect_ok <- ect_ok | (!is.na(qfr) & grepl("ENCLOSED_INTERLOBE_VOID|MULTI_COMPONENT_PINNAE", qfr))
  }
  ect_ok
}

quarantine_cauline_only_basal_cols_r <- function(df) {
  if (is.null(df) || nrow(df) == 0L) return(df)
  n_r <- nrow(df)
  is_cfb <- rep(FALSE, n_r)
  if ("morph_tier_source" %in% names(df)) {
    mts <- trimws(as.character(df$morph_tier_source))
    is_cfb <- is_cfb | (!is.na(mts) & mts == "Cauline_Only_Fallback")
  }
  if ("basal_leaf_count" %in% names(df)) {
    blc <- suppressWarnings(as.integer(df$basal_leaf_count))
    is_cfb <- is_cfb | (!is.na(blc) & blc == 0L)
  }
  if (!any(is_cfb)) return(df)
  if ("morph_tier_source" %in% names(df)) df$morph_tier_source[is_cfb] <- "Cauline_Only_Fallback"
  bas_pat_cols <- grep("^[ABCD][0-9]+$|^PC[0-9]+$|^allom_resid_PC[0-9]+$|^vest_", names(df), value = TRUE)
  bas_named <- c(
    paste0("ECT_PC", seq_len(8L)), "ect_lobe_complexity", "ect_lobe_symmetry", "rosette_ECT1_iqr",
    "solidity", "q25_solidity", "dissection_index", "dissected_leaf_fraction", "aspect_ratio",
    "circularity", "extent", "archetype_score", "centroid_size", "centroid_size_px",
    "log_centsize", "log_centsize_mm", "log_centsize_unboxed", "area_px", "area_mm2",
    "blade_length_px", "blade_length_mm", "blade_width_px", "blade_width_mm",
    "petiole_length_px", "petiole_length_mm", "petiole_width_px", "petiole_width_mm",
    "petiole_to_blade_ratio", "total_basal_leaf_length_mm", "rosette_span_mm",
    "bas_blade_wid_q75", "bas_blade_wid_iqr", "bas_bci_max", "abs_C1_med", "abs_B2_med",
    "base_angle_deg", "apex_angle_deg", "lamina_curvature", "lamina_trace_length_px",
    "lamina_trace_length_mm", "basal_cordate_index", "margin_serration_index",
    "margin_tooth_acuteness", "terminal_lobe_area_frac", "sinus_indentation_ratio",
    "lateral_lobe_count", "tooth_freq_per_cm", "sym_var", "asym_var", "pct_asymmetry",
    "harmonic_roughness", "foliar_variance", "within_rosette_efa_dispersion",
    "leaf_quality_weight", "is_dissected", "basal_vs_cauline_length_ratio",
    "basal_vs_cauline_solidity_delta", "basal_to_cauline_wool_delta",
    "heteroblasty_efa_distance", "heteroblasty_ect_distance", "blade_cie_l_norm",
    "blade_cie_l_sd", "blade_cie_l_sheet_delta", "blade_cie_l_q85_sheet_delta",
    "basal_zone_cie_l_delta", "blade_cie_a_delta", "blade_cie_b_delta", "abaxial_cie_l_sheet_delta"
  )
  mask_cols <- intersect(unique(c(bas_pat_cols, bas_named)), names(df))
  idx_cfb <- which(is_cfb)
  for (cn in mask_cols) {
    v <- df[[cn]]
    df[[cn]][idx_cfb] <- if (is.logical(v)) NA else if (is.integer(v)) NA_integer_ else if (is.character(v)) NA_character_ else NA_real_
  }
  df
}

quarantine_step04_cauline_only_outputs_r <- function(df) {
  if (is.null(df) || nrow(df) == 0L) return(df)
  df <- quarantine_cauline_only_basal_cols_r(df)
  n_r <- nrow(df)
  is_cfb <- rep(FALSE, n_r)
  if ("morph_tier_source" %in% names(df)) is_cfb <- is_cfb | (!is.na(df$morph_tier_source) & trimws(as.character(df$morph_tier_source)) == "Cauline_Only_Fallback")
  if ("basal_leaf_count" %in% names(df)) is_cfb <- is_cfb | (!is.na(df$basal_leaf_count) & suppressWarnings(as.integer(df$basal_leaf_count)) == 0L)
  if (!any(is_cfb)) return(df)
  idx <- which(is_cfb)
  na_s04 <- intersect(c(
    "gmm_cluster", "gmm_uncertainty", "cda_predicted_taxon", "cda_posterior_prob", "cda_oof_posterior_prob",
    "cda_given_taxon_prob", "cda_sympatric_best_taxon", "cda_sympatric_posterior_prob", "cda_sympatric_bf_vs_given",
    "cda_second_taxon", "cda_second_posterior_prob", "cda_posterior_margin", "linear_cda_predicted_taxon",
    "linear_cda_posterior_prob", "hgb_predicted_taxon", "hgb_posterior_prob", "complex_local_taxon",
    "rare_taxon_lr_alert", "rare_taxon_lr_score", "can1", "can2", "can3", "ecoregion_cda_predicted",
    "ecoregion_cda_posterior_prob", "ecoregion_can1", "ecoregion_can2", "self_morph_mahal_d2", "self_morph_df",
    "self_morph_z", "target_congener_gold_d2", "cl_target_threshold", "type_morph_mahal_d2", "type_morph_df",
    "type_morph_z", "nearest_type_morph_taxon", "nearest_type_basionym", "nearest_type_basionym_d2",
    "type_morph_concordance", "is_typical_morphotype", "min_congener_mahal_d2", "min_congener_taxon",
    "min_congener_z", "open_set_novelty_p", "open_set_df", "conformal_prediction_set"
  ), names(df))
  for (cn in na_s04) {
    v <- df[[cn]]
    df[[cn]][idx] <- if (is.logical(v)) NA else if (is.integer(v)) NA_integer_ else if (is.character(v)) NA_character_ else NA_real_
  }
  for (fc in intersect(c("morphometric_outlier_flag", "misidentification_flag", "is_confident_label_noise"), names(df))) df[[fc]][idx] <- FALSE
  if ("is_passive" %in% names(df)) df$is_passive[idx] <- TRUE
  if ("triage_priority" %in% names(df)) df$triage_priority[idx] <- "CLEAN"
  if ("discordance_reason" %in% names(df)) {
    typ_i <- if ("is_type_specimen" %in% names(df)) (!is.na(df$is_type_specimen[idx]) & as.logical(df$is_type_specimen[idx])) else rep(FALSE, length(idx))
    df$discordance_reason[idx] <- ifelse(typ_i, "Verified_Tier1_Gold_Anchor", "Cauline_Only_Basal_Abstain")
  }
  df
}

apply_otu_confidence_routing_tier <- function(specimen_df, closed_leaf_df) {
  if (is.null(specimen_df) || nrow(specimen_df) == 0L || is.null(closed_leaf_df) || nrow(closed_leaf_df) == 0L) return(specimen_df)
  if (!("morph_tier_source" %in% names(specimen_df))) specimen_df$morph_tier_source <- rep("Basal_Rosette", nrow(specimen_df))
  if (exists("resolve_continuous_shoot_index_r", mode = "function")) {
    n_l <- nrow(closed_leaf_df)
    s_dev <- resolve_continuous_shoot_index_r(closed_leaf_df)
    out_l <- if ("is_contour_outlier" %in% names(closed_leaf_df)) (!is.na(closed_leaf_df$is_contour_outlier) & as.logical(closed_leaf_df$is_contour_outlier)) else rep(FALSE, n_l)
    typ_l <- if ("is_type_specimen" %in% names(closed_leaf_df)) (!is.na(closed_leaf_df$is_type_specimen) & as.logical(closed_leaf_df$is_type_specimen)) else rep(FALSE, n_l)
    eqc_l <- if ("efa_qc_pass" %in% names(closed_leaf_df)) !(tolower(trimws(as.character(closed_leaf_df$efa_qc_pass))) %in% c("0", "0.0", "false", "f", "no")) else rep(TRUE, n_l)
    ect_l <- .step03_ect_valid_leaf_mask(closed_leaf_df)
    any_qc_l <- eqc_l | ect_l
    lz_l <- if ("leaf_zone" %in% names(closed_leaf_df)) tolower(trimws(as.character(closed_leaf_df$leaf_zone))) else rep("basal", n_l)
    keep_l <- any_qc_l & ((!out_l) | typ_l)
    s_keys <- paste0(trimws(as.character(specimen_df$catalogNumber)), "__", ifelse(is.na(specimen_df$plant_individual_id), 0L, as.integer(specimen_df$plant_individual_id)))
    l_keys <- paste0(trimws(as.character(closed_leaf_df$catalogNumber)), "__", ifelse(is.na(closed_leaf_df$plant_individual_id), 0L, as.integer(closed_leaf_df$plant_individual_id)))
    grp_l <- split(seq_len(n_l), l_keys)
    blc_s <- if ("basal_leaf_count" %in% names(specimen_df)) suppressWarnings(as.integer(specimen_df$basal_leaf_count)) else rep(NA_integer_, nrow(specimen_df))
    typ_s <- if ("is_type_specimen" %in% names(specimen_df)) (!is.na(specimen_df$is_type_specimen) & as.logical(specimen_df$is_type_specimen)) else rep(FALSE, nrow(specimen_df))
    n_apical <- 0L
    for (i in seq_len(nrow(specimen_df))) {
      idx_raw <- grp_l[[s_keys[i]]]
      if (is.null(idx_raw) || length(idx_raw) == 0L) next
      idx_l <- idx_raw[keep_l[idx_raw]]; if (length(idx_l) == 0L) idx_l <- idx_raw[any_qc_l[idx_raw]]; if (length(idx_l) == 0L) idx_l <- idx_raw
      s_min_i <- min(s_dev[idx_l], na.rm = TRUE)
      all_caul <- all(!is.na(lz_l[idx_l]) & lz_l[idx_l] == "cauline") || (!is.na(blc_s[i]) && blc_s[i] == 0L)
      if (isTRUE(all_caul) || (is.finite(s_min_i) && s_min_i > 0.65)) {
        specimen_df$morph_tier_source[i] <- "Cauline_Only_Fallback"
        if (!isTRUE(typ_s[i])) {
          if ("authority_weight" %in% names(specimen_df)) specimen_df$authority_weight[i] <- 0.0
          if ("is_passive" %in% names(specimen_df)) specimen_df$is_passive[i] <- TRUE
        }
        n_apical <- n_apical + 1L
      } else {
        specimen_df$morph_tier_source[i] <- "Basal_Rosette"
      }
    }
    if (n_apical > 0L) {
      message(sprintf("[Step 03 Ontogeny Routing] Retained 100%% of leaves; marked %d cauline/apical OTUs as Cauline_Only_Fallback.", n_apical))
    }
  }
  specimen_df
}

.extract_harmonic_opt_from_cal <- function(cal_res, min_h = 6L, max_h = 24L, target_power = 0.99) {
  if (is.null(cal_res) || is.null(cal_res$q) || length(cal_res$q) == 0L) return(NULL)
  q_mat <- as.matrix(cal_res$q)
  q_vec <- if ("50%" %in% rownames(q_mat)) as.numeric(q_mat["50%", ]) else apply(q_mat, 2, stats::median, na.rm = TRUE)
  if (!any(is.finite(q_vec))) return(NULL)
  if (max(q_vec, na.rm = TRUE) <= 1.05) q_vec <- q_vec * 100.0
  h_nums <- suppressWarnings(as.integer(gsub("[^0-9]", "", colnames(q_mat))))
  if (length(h_nums) != length(q_vec) || any(is.na(h_nums))) h_nums <- seq_along(q_vec)
  tp <- if (is.null(target_power) || length(target_power) == 0L) 0.99 else suppressWarnings(as.numeric(target_power[1L]))
  thr_pct <- if (is.finite(tp) && tp <= 1.0) tp * 100.0 else if (is.finite(tp)) tp else 99.0
  hit_idx <- which(is.finite(q_vec) & q_vec >= thr_pct)
  pick_i <- if (length(hit_idx) > 0L) hit_idx[1L] else which.max(h_nums)
  h_val <- max(as.integer(min_h), min(as.integer(max_h), as.integer(h_nums[pick_i])))
  col_m <- match(h_val, h_nums)
  cum_p <- as.numeric(q_vec[if (!is.na(col_m)) col_m else pick_i])
  list(h_opt = as.integer(h_val), cum_pct = cum_p)
}

calibrate_dissection_aware_harmonics <- function(
  out_obj = NULL,
  harm_mat = NULL,
  solidity_vec = NULL,
  nb_h = 12L,
  min_h = 6L,
  max_h = 24L,
  target_power = 0.99
) {
  if (!exists("calibrate_harmonic_power_direct_r", mode = "function")) {
    for (p in c("scripts/morphometrics/step03_phase_and_ect_utils.R", "step03_phase_and_ect_utils.R")) {
      if (file.exists(p)) { source(p); break }
    }
  }
  if (exists("calibrate_harmonic_power_direct_r", mode = "function")) {
    return(calibrate_harmonic_power_direct_r(
      out_obj = out_obj, solidity_vec = solidity_vec, nb_h = nb_h,
      min_h = min_h, max_h = max_h, target_power = target_power
    ))
  }
  fb_h <- max(as.integer(min_h), min(as.integer(max_h), as.integer(if (is.null(nb_h) || is.na(nb_h)) 12L else nb_h)))
  list(h_opt = as.integer(fb_h), cum_pct = NA_real_)
}
