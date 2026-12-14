#!/usr/bin/env Rscript
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/ecology/niche_and_sdm/step05_famd_ecotype_utils.R
# Stream B compatibility facade delegating directly to clustvarsel +
# Boundary-Aware Student-t Potts-MRF + Nunes & Pearson (2017) Biogeographic Null
# (zero tandem PCA, zero heuristic label-string merges). Pure POSIX ERE.
# ==============================================================================

if (!exists("plantmatics_source_once", mode = "function") && file.exists("plantmatics/core/r_bridge/db_r_common_utils.R")) source("plantmatics/core/r_bridge/db_r_common_utils.R")
plantmatics_source_once("plantmatics/ecology/niche_and_sdm/step05_background_null_utils.R", "assign_contiguous_spatial_kmeans_blocks", optional = TRUE)
plantmatics_source_once("plantmatics/ecology/niche_and_sdm/step05_nunes_pearson_null.R", "run_nunes_pearson_biogeographic_null", optional = TRUE)
plantmatics_source_once("plantmatics/ecology/edaphic/step05_spatial_edaphic_mixture.R", "discover_spatial_edaphic_mixture", optional = TRUE)

generate_descriptive_ecotype_label <- function(df_sub, k_idx = 1L) {
  med_num <- function(cn) { if (!(cn %in% names(df_sub))) return(NA_real_); v <- suppressWarnings(as.numeric(df_sub[[cn]])); v <- v[is.finite(v)]; if (length(v) == 0L) NA_real_ else stats::median(v) }
  q25_num <- function(cn) { if (!(cn %in% names(df_sub))) return(NA_real_); v <- suppressWarnings(as.numeric(df_sub[[cn]])); v <- v[is.finite(v)]; if (length(v) == 0L) NA_real_ else as.numeric(stats::quantile(v, 0.25, names = FALSE)) }
  q75_num <- function(cn) { if (!(cn %in% names(df_sub))) return(NA_real_); v <- suppressWarnings(as.numeric(df_sub[[cn]])); v <- v[is.finite(v)]; if (length(v) == 0L) NA_real_ else as.numeric(stats::quantile(v, 0.75, names = FALSE)) }
  mode_chr <- function(cn) { if (!(cn %in% names(df_sub))) return(""); v <- trimws(as.character(df_sub[[cn]])); v <- v[!is.na(v) & nzchar(v) & !(tolower(v) %in% c("unknown", "unknown_lithology", "na"))]; if (length(v) == 0L) "" else names(sort(table(v), decreasing = TRUE))[1L] }
  lith <- mode_chr("macrostrat_lith_class")
  if (!nzchar(lith)) lith <- mode_chr("sgmc_lithology_class")
  lith_tok <- if (grepl("Ultramafic", lith, ignore.case = TRUE)) "Ultramafic"
    else if (grepl("Mafic", lith, ignore.case = TRUE)) "Mafic"
    else if (grepl("Carbonate", lith, ignore.case = TRUE)) "Calcareous"
    else if (grepl("Felsic|Granit", lith, ignore.case = TRUE)) "Felsic"
    else if (grepl("Siliciclastic", lith, ignore.case = TRUE)) "Siliciclastic"
    else if (grepl("Unconsolidated", lith, ignore.case = TRUE)) "Unconsolidated" else "Mixed"
  bd <- med_num("fine_bedrock_depth_cm"); ro <- med_num("ssurgo_rock_outcrop_pct")
  d_ro <- med_num("ssurgo_disk_outcrop_prob"); ler <- med_num("outcrop_ler_10km")
  lith_idx <- med_num("lithic_outcrop_index"); q75_li <- q75_num("lithic_outcrop_index")
  elev <- med_num("elevation_m"); q25_el <- q25_num("elevation_m")
  sand <- med_num("fine_soil_sand"); silt <- med_num("soil_silt_pct")
  bio18 <- med_num("bio18_precip_warmest_qtr"); bio5 <- med_num("bio5_max_temp_warmest_month"); bio6 <- med_num("bio6_min_temp_coldest_month")
  lat_m <- med_num("decimalLatitude"); if (!is.finite(lat_m)) lat_m <- med_num("latitude")
  lon_m <- med_num("decimalLongitude"); if (!is.finite(lon_m)) lon_m <- med_num("longitude")
  is_wet <- if ("is_nwi_wetland" %in% names(df_sub)) mean(!is.na(df_sub$is_nwi_wetland) & toupper(as.character(df_sub$is_nwi_wetland)) %in% c("TRUE", "T", "1", "1.0")) >= 0.45 else grepl("Palustrine|Riverine|Lacustrine|Estuarine", mode_chr("nwi_wetland_system"))
  is_silt_prairie <- is.finite(silt) && silt >= 45.0 && (!is.finite(bd) || bd >= 55.0)
  ro_frac <- if ("is_rock_outcrop" %in% names(df_sub)) mean(!is.na(df_sub$is_rock_outcrop) & toupper(as.character(df_sub$is_rock_outcrop)) %in% c("TRUE", "T", "1", "1.0")) else 0.0
  up_el <- is.finite(elev) && elev >= 120.0 && (!is.finite(q25_el) || q25_el >= 60.0)
  is_out <- !is_silt_prairie && ((is.finite(bd) && bd <= 100.0) || (is.finite(ro) && ro >= 15.0) || (is.finite(d_ro) && d_ro >= 0.12) || (is.finite(ler) && ler >= 0.50) || (is.finite(lith_idx) && lith_idx >= 0.25) || (ro_frac >= 0.50) || (up_el && is.finite(q75_li) && q75_li >= 0.55))
  sub_tok <- if (is_out && up_el) "Lithic_Upland" else if (is_out) "Lithic_Outcrop"
    else if (is_silt_prairie) { if ((is.finite(lon_m) && lon_m <= -87.0) || (is.finite(bio5) && bio5 >= 32.5 && is.finite(bio18) && bio18 <= 345.0)) "Silty_Prairie_Plains" else "Silty_Loam_Upland" }
    else if (is_wet) {
      if ((is.finite(silt) && silt >= 35.0) || (is.finite(lon_m) && lon_m <= -87.0)) "Warm_Prairie_Loam_Basin"
      else if ((is.finite(lat_m) && lat_m >= 34.5) || (is.finite(bio6) && bio6 <= 1.5)) { if (is.finite(sand) && sand >= 55.0) "MidAtlantic_Coastal_Sand" else "MidAtlantic_Coastal_Basin" }
      else if (is.finite(lon_m) && lon_m <= -85.5) "Gulf_Coastal_Sand_Basin"
      else if ((is.finite(sand) && sand >= 55.0) || (is.finite(lat_m) && lat_m <= 33.8)) "Southern_Deep_Sand_Basin" else "Wetland_Basin"
    } else if (is.finite(sand) && sand >= 55.0 && is.finite(elev) && elev <= 75.0) {
      if ((is.finite(lat_m) && lat_m >= 34.5) || (is.finite(bio6) && bio6 <= 1.5)) "MidAtlantic_Coastal_Sand" else if (is.finite(lon_m) && lon_m <= -85.5) "Gulf_Coastal_Sand" else "SE_Atlantic_Deep_Sand"
    } else if (is.finite(silt) && silt >= 34.0 && (!is.finite(bio18) || bio18 <= 335.0)) "Subhumid_Silty_Plains"
    else if (is.finite(bio5) && bio5 >= 33.0 && is.finite(bio18) && bio18 <= 310.0) "Warm_Subhumid_Plains"
    else if (is.finite(elev) && elev >= 550.0) "Montane_Upland" else if (is.finite(elev) && elev >= 180.0) "Piedmont_Upland" else if (is.finite(sand) && sand >= 60.0) "Deep_Sand" else "Mesic_Matrix"
  sprintf("Ecotype_%d_%s_%s", as.integer(k_idx), lith_tok, sub_tok)
}

.spatial_block_oof_ecotype_bal_acc <- function(X_df, coords_mat, cl_vec, n_folds = 5L, seed = 42L) {
  cl_f <- factor(cl_vec); lvls <- levels(cl_f); K <- length(lvls)
  if (K < 2L || nrow(X_df) < 16L || !requireNamespace("ranger", quietly = TRUE)) return(NA_real_)
  folds <- if (exists("assign_contiguous_spatial_kmeans_blocks", mode = "function")) {
    assign_contiguous_spatial_kmeans_blocks(coords_mat, k = as.integer(n_folds), group_vec = cl_vec, deme_tol_km = 1.0, seed = seed)
  } else rep(1L, nrow(X_df))
  if (length(unique(folds)) < 2L) return(NA_real_)
  preds <- factor(rep(NA_character_, nrow(X_df)), levels = lvls)
  n_th <- if (exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(64L, 64L) else 1L
  dat <- as.data.frame(X_df); dat$.eco_y <- cl_f
  for (f in sort(unique(folds))) {
    tr <- which(folds != f); te <- which(folds == f)
    if (length(tr) < 10L || length(te) < 1L || length(unique(cl_f[tr])) < 2L) next
    dtr <- dat[tr, , drop = FALSE]; dtr$.eco_y <- droplevels(dtr$.eco_y)
    wt <- 1.0 / sqrt(pmax(1.0, as.numeric(table(dtr$.eco_y)))); names(wt) <- levels(dtr$.eco_y)
    fit <- tryCatch(ranger::ranger(.eco_y ~ ., data = dtr, num.trees = 250L, class.weights = wt, num.threads = n_th, seed = as.integer(seed + f)), error = function(e) NULL)
    if (!is.null(fit)) preds[te] <- factor(as.character(stats::predict(fit, data = dat[te, , drop = FALSE], num.threads = n_th)$predictions), levels = lvls)
  }
  ok <- !is.na(preds)
  if (sum(ok) < 10L) return(NA_real_)
  recs <- vapply(lvls, function(lv) { ii <- which(ok & cl_f == lv); if (length(ii) == 0L) NA_real_ else mean(preds[ii] == lv) }, numeric(1))
  mean(recs[is.finite(recs)])
}

.azonal_fidelity_frac <- function(df_sub) {
  n <- nrow(df_sub); if (n == 0L) return(0.0)
  flag <- rep(FALSE, n)
  if ("is_rock_outcrop" %in% names(df_sub)) flag <- flag | (!is.na(df_sub$is_rock_outcrop) & toupper(as.character(df_sub$is_rock_outcrop)) %in% c("TRUE", "T", "1", "1.0"))
  if ("ssurgo_rock_outcrop_pct" %in% names(df_sub)) { v <- suppressWarnings(as.numeric(df_sub$ssurgo_rock_outcrop_pct)); flag <- flag | (is.finite(v) & v >= 15.0) }
  if ("ssurgo_disk_outcrop_prob" %in% names(df_sub)) { v <- suppressWarnings(as.numeric(df_sub$ssurgo_disk_outcrop_prob)); flag <- flag | (is.finite(v) & v >= 0.12) }
  if ("outcrop_ler_10km" %in% names(df_sub)) { v <- suppressWarnings(as.numeric(df_sub$outcrop_ler_10km)); flag <- flag | (is.finite(v) & v >= 0.50) }
  if ("fine_bedrock_depth_cm" %in% names(df_sub)) { v <- suppressWarnings(as.numeric(df_sub$fine_bedrock_depth_cm)); flag <- flag | (is.finite(v) & v <= 50.0) }
  if ("lithic_outcrop_index" %in% names(df_sub)) { v <- suppressWarnings(as.numeric(df_sub$lithic_outcrop_index)); flag <- flag | (is.finite(v) & v >= 0.55) }
  if ("soil_ultramafic_ni_cr_index" %in% names(df_sub)) { v <- suppressWarnings(as.numeric(df_sub$soil_ultramafic_ni_cr_index)); flag <- flag | (is.finite(v) & v >= 1.50) }
  mean(flag)
}

discover_famd_gmm_ecotypes <- function(
  df, num_cols = NULL, cat_cols = character(0),
  max_k = 4L, min_n_default = 12L, min_n_azonal = 8L, bc_merge_thresh = 0.25,
  ridgeline_merge_thresh = 0.85, min_oof_bal_acc = 0.70, env_dir = NULL, seed = 42L
) {
  # Strictly delegates to Stream B clustvarsel + Boundary-Aware Student-t Potts-MRF + Nunes-Pearson Null
  discover_spatial_edaphic_mixture(
    df = df, num_cols = num_cols, max_k = min(4L, as.integer(max_k)),
    min_n_default = as.integer(min_n_default), min_n_azonal = as.integer(min_n_azonal),
    min_oof_bal_acc = as.numeric(min_oof_bal_acc), env_dir = env_dir, seed = as.integer(seed)
  )
}

discover_sector_stratified_ecotypes <- function(df, macro_df = NULL, num_cols = NULL, env_dir = NULL, seed = 42L) {
  n <- nrow(df)
  if (n < 28L) return(discover_spatial_edaphic_mixture(df, num_cols = num_cols, env_dir = env_dir, seed = seed))
  sec_v <- if ("biogeographic_sector" %in% names(df)) trimws(ifelse(is.na(df$biogeographic_sector), "", as.character(df$biogeographic_sector))) else rep("", n)
  if (!any(nzchar(sec_v) & sec_v != "Continuous_Range") && exists("compute_geographic_disjunction_audit", mode = "function")) {
    da <- tryCatch(compute_geographic_disjunction_audit(df), error = function(e) NULL)
    if (!is.null(da) && length(da$sector_vec) == n) sec_v <- trimws(ifelse(is.na(da$sector_vec), "", as.character(da$sector_vec)))
  }
  disj_secs <- sort(unique(sec_v[nzchar(sec_v) & sec_v != "Continuous_Range"]))
  if (length(disj_secs) == 0L) {
    res <- discover_spatial_edaphic_mixture(df, num_cols = num_cols, env_dir = env_dir, seed = seed)
    res$sector_vec <- sec_v
    return(res)
  }
  lat_v <- if ("latitude" %in% names(df)) suppressWarnings(as.numeric(df$latitude)) else if ("decimalLatitude" %in% names(df)) suppressWarnings(as.numeric(df$decimalLatitude)) else rep(NA_real_, n)
  lon_v <- if ("longitude" %in% names(df)) suppressWarnings(as.numeric(df$longitude)) else if ("decimalLongitude" %in% names(df)) suppressWarnings(as.numeric(df$decimalLongitude)) else rep(NA_real_, n)
  quar_v <- if ("is_centroid_or_inst_coord" %in% names(df)) (!is.na(df$is_centroid_or_inst_coord) & toupper(as.character(df$is_centroid_or_inst_coord)) %in% c("TRUE", "T", "1", "1.0")) else rep(FALSE, n)
  is_nov_v <- (if ("concept_synonymy_status" %in% names(df)) (!is.na(df$concept_synonymy_status) & trimws(as.character(df$concept_synonymy_status)) == "Putative_Novel_Query") else rep(FALSE, n)) |
              (if ("species_standardized" %in% names(df)) (!is.na(df$species_standardized) & grepl("^Packera[[:space:]]+sp\\.?[[:space:]]+nov\\.?$", trimws(as.character(df$species_standardized)), ignore.case = TRUE)) else rep(FALSE, n))
  pw <- compute_uncertainty_disk_precision_weights(df, train_max_unc_m = 2500.0, passive_max_unc_m = 5000.0)
  sec_grp <- ifelse(sec_v %in% disj_secs, sec_v, "Primary_Contiguous_Sector")
  all_secs <- c("Primary_Contiguous_Sector", disj_secs)
  sec_fits <- list(); any_edaph_split <- FALSE
  has_disj <- length(disj_secs) >= 1L
  sec_max_k <- if (has_disj) 2L else 3L
  for (si in seq_along(all_secs)) {
    sc <- all_secs[si]; idx_s <- which(sec_grp == sc)
    n_tr_s <- sum(pw$is_train_eligible[idx_s] & !quar_v[idx_s] & !is_nov_v[idx_s], na.rm = TRUE)
    min_tr_sec <- if (sc == "Primary_Contiguous_Sector") 20L else 60L
    fit_s <- if (length(idx_s) >= 28L && n_tr_s >= min_tr_sec) discover_spatial_edaphic_mixture(df[idx_s, , drop = FALSE], num_cols = num_cols, max_k = sec_max_k, env_dir = env_dir, seed = as.integer(seed + (si - 1L) * 31L)) else list(accepted = FALSE, k_opt = 1L)
    if (isTRUE(fit_s$accepted) && fit_s$k_opt >= 2L) any_edaph_split <- TRUE
    sec_fits[[sc]] <- list(idx = idx_s, fit = fit_s)
  }
  if (!any_edaph_split) {
    res_pool <- discover_spatial_edaphic_mixture(df, num_cols = num_cols, env_dir = env_dir, seed = seed)
    res_pool$sector_vec <- sec_v
    return(res_pool)
  }
  out_lbls <- rep(NA_character_, n); out_tier <- rep(NA_character_, n); k_counter <- 0L; best_met <- NULL; sel_v <- character(0); b_val <- NA_real_; np_val <- NA_real_
  for (sc in all_secs) {
    idx_s <- sec_fits[[sc]]$idx; fit_s <- sec_fits[[sc]]$fit
    if (isTRUE(fit_s$accepted) && fit_s$k_opt >= 2L) {
      if (is.null(best_met)) { best_met <- fit_s$metrics; sel_v <- fit_s$selected_vars; b_val <- fit_s$potts_beta; np_val <- fit_s$nunes_p }
      for (rl in unique(stats::na.omit(fit_s$labels))) {
        k_counter <- k_counter + 1L
        new_rl <- sub("^Ecotype_[0-9]+_", sprintf("Ecotype_%d_", k_counter), rl)
        hit_r <- idx_s[!is.na(fit_s$labels) & fit_s$labels == rl]
        out_lbls[hit_r] <- new_rl; out_tier[hit_r] <- fit_s$assignment_tier[!is.na(fit_s$labels) & fit_s$labels == rl]
      }
    } else {
      k_counter <- k_counter + 1L
      unim_tok <- if (sc == "Primary_Contiguous_Sector") sub("^Ecotype_[0-9]+_", "", generate_descriptive_ecotype_label(df[idx_s, , drop = FALSE], 1L)) else sc
      unim_lbl <- sprintf("Ecotype_%d_%s", k_counter, unim_tok)
      tr_s <- idx_s[is.finite(lat_v[idx_s]) & is.finite(lon_v[idx_s]) & !is_nov_v[idx_s] & pw$is_train_eligible[idx_s]]
      pa_s <- idx_s[is.finite(lat_v[idx_s]) & is.finite(lon_v[idx_s]) & !quar_v[idx_s] & !is_nov_v[idx_s] & pw$is_passive_eligible[idx_s]]
      if (length(tr_s) > 0L) { out_lbls[tr_s] <- unim_lbl; out_tier[tr_s] <- "Fine_GPS_Core" }
      if (length(pa_s) > 0L) { out_lbls[pa_s] <- unim_lbl; out_tier[pa_s] <- "Coarse_Env_Projected" }
    }
  }
  list(
    accepted = TRUE, k_opt = length(unique(stats::na.omit(out_lbls))),
    labels = out_lbls, assignment_tier = out_tier, sector_vec = sec_v,
    selected_vars = sel_v, potts_beta = b_val, nunes_p = np_val,
    reason = "Accepted_Sector_Stratified_PottsMRF", metrics = if (!is.null(best_met)) best_met else list()
  )
}
