#!/usr/bin/env Rscript
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: scripts/analysis/step05_famd_ecotype_utils.R
# Continuous pedo-geochemical mclust GMM ecotype discovery with Ray-Lindsay
# ridgeline merging, accessible-M spatial nulls, and blind corroboration (NCU)
# ==============================================================================

if (!exists("assign_contiguous_spatial_kmeans_blocks", mode = "function")) {
  for (.bn_p in c("scripts/analysis/step05_background_null_utils.R", file.path(dirname(c(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), unlist(lapply(sys.frames(), function(fr) fr$ofile)))), "step05_background_null_utils.R"))) {
    if (!is.na(.bn_p) && nzchar(.bn_p) && file.exists(.bn_p)) { source(.bn_p); break }
  }
}

generate_descriptive_ecotype_label <- function(df_sub, k_idx = 1L) {
  med_num <- function(cn) { if (!(cn %in% names(df_sub))) return(NA_real_); v <- suppressWarnings(as.numeric(df_sub[[cn]])); v <- v[is.finite(v)]; if (length(v) == 0L) NA_real_ else stats::median(v) }
  mode_chr <- function(cn) { if (!(cn %in% names(df_sub))) return(""); v <- trimws(as.character(df_sub[[cn]])); v <- v[!is.na(v) & nzchar(v) & !(tolower(v) %in% c("unknown", "unknown_lithology", "na"))]; if (length(v) == 0L) "" else names(sort(table(v), decreasing = TRUE))[1L] }
  lith <- mode_chr("sgmc_lithology_class")
  lith_tok <- if (grepl("Ultramafic", lith)) "Ultramafic" else if (grepl("Mafic", lith)) "Mafic" else if (grepl("Carbonate", lith)) "Calcareous" else if (grepl("Felsic", lith)) "Felsic" else if (grepl("Siliciclastic", lith)) "Siliciclastic" else if (grepl("Unconsolidated", lith)) "Unconsolidated" else "Mixed"
  bd <- med_num("fine_bedrock_depth_cm"); ro <- med_num("ssurgo_rock_outcrop_pct"); elev <- med_num("elevation_m"); sand <- med_num("fine_soil_sand"); silt <- med_num("soil_silt_pct")
  bio18 <- med_num("bio18_precip_warmest_qtr"); bio5 <- med_num("bio5_max_temp_warmest_month"); bio6 <- med_num("bio6_min_temp_coldest_month"); lat_m <- med_num("decimalLatitude"); lon_m <- med_num("decimalLongitude")
  is_wet <- if ("is_nwi_wetland" %in% names(df_sub)) mean(!is.na(df_sub$is_nwi_wetland) & toupper(as.character(df_sub$is_nwi_wetland)) %in% c("TRUE", "T", "1", "1.0")) >= 0.45 else grepl("Palustrine|Riverine|Lacustrine|Estuarine", mode_chr("nwi_wetland_system"))
  is_silt_prairie <- is.finite(silt) && silt >= 45.0 && (!is.finite(bd) || bd >= 55.0)
  is_out <- !is_silt_prairie && ((is.finite(bd) && bd <= 60.0) || (is.finite(ro) && ro >= 15.0) || ("is_rock_outcrop" %in% names(df_sub) && mean(!is.na(df_sub$is_rock_outcrop) & toupper(as.character(df_sub$is_rock_outcrop)) %in% c("TRUE", "T", "1", "1.0")) >= 0.35))
  sub_tok <- if (is_out && is.finite(elev) && elev >= 120.0) "Lithic_Upland" else if (is_out) "Lithic_Outcrop"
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
    else if (is.finite(elev) && elev >= 220.0) "Montane_Upland" else if (is.finite(sand) && sand >= 60.0) "Deep_Sand" else "Mesic_Matrix"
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
  n_th <- if (exists("resolve_packera_workers", mode = "function")) resolve_packera_workers(64L, 64L) else 1L
  dat <- X_df; dat$.eco_y <- cl_f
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
  if ("fine_bedrock_depth_cm" %in% names(df_sub)) { v <- suppressWarnings(as.numeric(df_sub$fine_bedrock_depth_cm)); flag <- flag | (is.finite(v) & v <= 50.0) }
  if ("lithic_outcrop_index" %in% names(df_sub)) { v <- suppressWarnings(as.numeric(df_sub$lithic_outcrop_index)); flag <- flag | (is.finite(v) & v >= 0.55) }
  if ("soil_ultramafic_ni_cr_index" %in% names(df_sub)) { v <- suppressWarnings(as.numeric(df_sub$soil_ultramafic_ni_cr_index)); flag <- flag | (is.finite(v) & v >= 1.50) }
  mean(flag)
}

.detrend_soil_chem_geo <- function(v, lat_g, lon_g, elev_g, d_km, strata_vec = NULL) {
  if (length(v) < 16L) return(v)
  G_raw <- cbind(lat = lat_g, lon = lon_g, elev = ifelse(is.finite(elev_g), elev_g, stats::median(elev_g[is.finite(elev_g)], na.rm = TRUE)))
  keep_g <- vapply(seq_len(ncol(G_raw)), function(j) { f <- is.finite(G_raw[, j]); sum(f) >= 12L && is.finite(stats::sd(G_raw[f, j])) && stats::sd(G_raw[f, j]) > 1e-4 }, logical(1))
  if (!any(keep_g)) return(v)
  Gc <- scale(G_raw[, keep_g, drop = FALSE], center = TRUE, scale = FALSE)
  if (!is.null(strata_vec) && length(unique(strata_vec)) >= 2L && sum(table(strata_vec) >= 4L) >= 2L) {
    X_aux <- stats::model.matrix(~ factor(strata_vec) + Gc); b_hat <- tryCatch(qr.coef(qr(X_aux), v)[utils::tail(seq_len(ncol(X_aux)), ncol(Gc))], error = function(e) rep(0.0, ncol(Gc)))
    b_hat[!is.finite(b_hat)] <- 0.0; return(as.numeric(v - Gc %*% b_hat))
  }
  loc_p <- which(upper.tri(d_km) & is.finite(d_km) & (d_km > 2.0) & (d_km <= 250.0), arr.ind = TRUE)
  if (nrow(loc_p) < 25L) return(v)
  dv <- v[loc_p[, 1L]] - v[loc_p[, 2L]]; sm_ok <- abs(dv) <= (2.5 * max(1e-6, stats::mad(dv, center = 0.0, constant = 1.4826, na.rm = TRUE)))
  if (sum(sm_ok) < 20L) return(v)
  b_loc <- tryCatch(qr.coef(qr(Gc[loc_p[sm_ok, 1L], , drop = FALSE] - Gc[loc_p[sm_ok, 2L], , drop = FALSE]), dv[sm_ok]), error = function(e) rep(0.0, ncol(Gc)))
  b_loc[!is.finite(b_loc)] <- 0.0; adj <- as.numeric(Gc %*% b_loc); sd_v <- max(1e-6, stats::sd(v, na.rm = TRUE))
  if (stats::sd(adj, na.rm = TRUE) > 0.45 * sd_v) adj <- adj * (0.45 * sd_v / stats::sd(adj, na.rm = TRUE))
  v - adj
}

discover_famd_gmm_ecotypes <- function(
  df, num_cols = NULL, cat_cols = character(0),
  max_k = 6L, min_n_default = 12L, min_n_azonal = 8L, bc_merge_thresh = 0.25,
  ridgeline_merge_thresh = 0.85, min_oof_bal_acc = 0.70, env_dir = NULL, seed = 42L
) {
  n <- nrow(df)
  fail_ret <- function(reason) list(accepted = FALSE, k_opt = 1L, labels = rep(NA_character_, n), assignment_tier = rep(NA_character_, n), reason = reason, metrics = list())
  if (n < 28L || !requireNamespace("mclust", quietly = TRUE)) return(fail_ret("Insufficient_N_or_mclust"))
  # LOCKED DECISION 5: Blind corroboration reserves habitat_text_class, sgmc_lithology_class, and outcrop_class strictly outside clustering
  cat_cols <- setdiff(as.character(cat_cols), c("habitat_text_class", "sgmc_lithology_class", "outcrop_class"))
  if ("soil_ca_mg_molar_ratio" %in% names(df) && !("log_ca_mg_molar" %in% names(df))) {
    v_cm <- suppressWarnings(as.numeric(df$soil_ca_mg_molar_ratio))
    df$log_ca_mg_molar <- ifelse(is.finite(v_cm) & v_cm > 0.0, log(pmax(1e-3, v_cm)), NA_real_)
  }

  lat_v <- if ("latitude" %in% names(df)) suppressWarnings(as.numeric(df$latitude)) else if ("decimalLatitude" %in% names(df)) suppressWarnings(as.numeric(df$decimalLatitude)) else rep(NA_real_, n)
  lon_v <- if ("longitude" %in% names(df)) suppressWarnings(as.numeric(df$longitude)) else if ("decimalLongitude" %in% names(df)) suppressWarnings(as.numeric(df$decimalLongitude)) else rep(NA_real_, n)
  elev_v <- if ("elevation_m" %in% names(df)) suppressWarnings(as.numeric(df$elevation_m)) else rep(NA_real_, n)
  is_nov_famd <- rep(FALSE, n)
  if ("concept_synonymy_status" %in% names(df)) is_nov_famd <- is_nov_famd | (!is.na(df$concept_synonymy_status) & trimws(as.character(df$concept_synonymy_status)) == "Putative_Novel_Query")
  if ("species_standardized" %in% names(df)) is_nov_famd <- is_nov_famd | (!is.na(df$species_standardized) & grepl("^Packera[[:space:]]+sp\\.?[[:space:]]+nov\\.?$", trimws(as.character(df$species_standardized)), ignore.case = TRUE))
  quar_v <- if ("is_centroid_or_inst_coord" %in% names(df)) (!is.na(df$is_centroid_or_inst_coord) & toupper(as.character(df$is_centroid_or_inst_coord)) %in% c("TRUE", "T", "1", "1.0")) else rep(FALSE, n)
  noise_v <- if ("is_confident_label_noise" %in% names(df)) (!is.na(df$is_confident_label_noise) & toupper(as.character(df$is_confident_label_noise)) %in% c("TRUE", "T", "1", "1.0")) else rep(FALSE, n)
  geo_ok <- is.finite(lat_v) & is.finite(lon_v) & !is_nov_famd & !quar_v & !noise_v
  ed_elig <- if ("is_edaphic_eligible_coord" %in% names(df)) (!is.na(df$is_edaphic_eligible_coord) & toupper(as.character(df$is_edaphic_eligible_coord)) %in% c("TRUE", "T", "1", "1.0")) else if (exists("is_micro_scale_coord_eligible", mode = "function")) is_micro_scale_coord_eligible(df, max_uncertainty_m = 1000.0) else rep(TRUE, n)
  idx_geo <- which(geo_ok & ed_elig); if (length(idx_geo) < 20L) return(fail_ret("Insufficient_Fine_GPS_Edaphic_Anchors"))
  d_geo_km <- if (exists("compute_haversine_dist_km_matrix", mode = "function")) compute_haversine_dist_km_matrix(cbind(lon_v[idx_geo], lat_v[idx_geo])) else 111.32 * as.matrix(stats::dist(cbind(lon_v[idx_geo] * cos(mean(lat_v[idx_geo]) * pi / 180.0), lat_v[idx_geo])))
  if (max(d_geo_km, na.rm = TRUE) < 20.0) return(fail_ret("Single_Outcrop_Span_Lt_20km"))
  deme_10k <- paste0(floor(lat_v[idx_geo] / 0.08983), "_", floor(lon_v[idx_geo] / (0.08983 / pmax(0.25, cos(lat_v[idx_geo] * pi / 180.0)))))
  if (length(unique(deme_10k)) < 2L) return(fail_ret("Single_10km_Spatial_Deme"))

  # Strictly continuous pedo-geochemical & hydro-topographic substrate features (zero CHELSA bio1..bio19, zero categorical SGMC/outcrop/habitat_text)
  sub_core <- c("fine_soil_ph", "ilr_texture_1", "ilr_texture_2", "fine_soil_cec", "fine_cfvo_pct",
                "fine_bedrock_depth_cm", "lithic_outcrop_index", "wetland_seepage_index", "topo_tri_500m",
                "topo_slope_deg", "topo_twi_30m", "ssurgo_rock_outcrop_pct", "ssurgo_aws_0_50cm",
                "log_ca_mg_molar", "soil_ultramafic_ni_cr_index", "soil_ca_pct", "soil_mg_pct")
  tex_fb <- if (!any(c("ilr_texture_1", "ilr_texture_2") %in% names(df))) c("fine_soil_sand", "fine_soil_clay", "soil_silt_pct") else character(0)
  allow_sub <- c(sub_core, tex_fb)
  in_sub <- if (is.null(num_cols) || length(num_cols) == 0L) allow_sub else intersect(unique(c(num_cols, allow_sub)), allow_sub)
  cand_num <- intersect(in_sub[!grepl("^(bio[0-9]*|summer_moisture_|maritime_continentality_|elev|doy|delta_doy|hopkins_)", in_sub, ignore.case = TRUE)], names(df))
  sub_g <- df[idx_geo, , drop = FALSE]
  keep_num <- cand_num[vapply(cand_num, function(cc) {
    v <- suppressWarnings(as.numeric(sub_g[[cc]])); f <- is.finite(v)
    sum(f) >= max(10L, as.integer(0.50 * nrow(sub_g))) && is.finite(stats::sd(v[f])) && stats::sd(v[f]) > 1e-8
  }, logical(1))]
  if (length(keep_num) < 3L) return(fail_ret("Insufficient_Substrate_Predictors"))

  keep_cat <- character(0); cat_list <- list()
  for (cc in intersect(cat_cols, names(sub_g))) {
    fc <- if (identical(cc, "is_rock_outcrop")) ifelse(!is.na(sub_g[[cc]]) & toupper(as.character(sub_g[[cc]])) %in% c("TRUE", "T", "1", "1.0"), "Outcrop_Lithic", "Matrix_Soil") else {
      x <- trimws(as.character(sub_g[[cc]])); x[is.na(x) | !nzchar(x) | tolower(x) %in% c("na", "unknown_lithology")] <- if (identical(cc, "nwi_wetland_system")) "Upland" else "Unknown"
      tb_c <- table(x); rl <- names(tb_c[tb_c < 4L]); if (length(rl) > 0L) x[x %in% rl] <- "Other"; x
    }
    if (length(unique(fc)) >= 2L && sum(table(fc) >= 4L) >= 2L) { cat_list[[cc]] <- factor(fc); keep_cat <- c(keep_cat, cc) }
  }
  strata_g <- if (length(keep_cat) >= 1L) do.call(paste, c(lapply(cat_list, as.character), sep = "__")) else NULL
  soil_chem_set <- c("fine_soil_ph", "ilr_texture_1", "ilr_texture_2", "fine_soil_cec", "fine_cfvo_pct", "fine_soil_sand", "fine_soil_clay", "soil_silt_pct", "log_ca_mg_molar", "soil_ultramafic_ni_cr_index", "soil_ca_pct", "soil_mg_pct")
  X_mix <- data.frame(row.names = seq_len(nrow(sub_g)))
  for (cc in keep_num) {
    v <- suppressWarnings(as.numeric(sub_g[[cc]])); med <- stats::median(v[is.finite(v)], na.rm = TRUE)
    v[!is.finite(v)] <- if (is.finite(med)) med else 0.0
    if (cc %in% soil_chem_set) v <- .detrend_soil_chem_geo(v, lat_v[idx_geo], lon_v[idx_geo], elev_v[idx_geo], d_geo_km, strata_g)
    X_mix[[cc]] <- v
  }
  for (cc in keep_cat) X_mix[[cc]] <- cat_list[[cc]]

  m_res <- if (exists(".build_mixed_famd_or_pca_coords", mode = "function")) {
    .build_mixed_famd_or_pca_coords(X_mix, keep_num, keep_cat, min_dims = 3L, max_dims = 6L, var_target = 65.0, famd_max_ncp = 6L, pca_max_dims = 5L)
  } else {
    pca <- stats::prcomp(X_mix[, keep_num, drop = FALSE], center = TRUE, scale. = TRUE); nd <- max(3L, min(5L, ncol(pca$x)))
    list(coords = pca$x[, seq_len(nd), drop = FALSE], n_dims = nd, var_nd = round(100.0 * sum(pca$sdev[seq_len(nd)]^2) / max(1e-9, sum(pca$sdev^2)), 2))
  }
  ord_coords <- m_res$coords; n_dims <- m_res$n_dims; var_nd <- m_res$var_nd

  # Fit ellipsoidal mclust GMM over G = 1..max_k with parsimonious Delta-ICL elbow
  suppressPackageStartupMessages(library(mclust))
  k_cap <- min(as.integer(max_k), max(2L, as.integer(floor(nrow(sub_g) / 14L))))
  rng_exec <- function(s, ex) if (exists("with_preserved_rng_seed_r", mode = "function")) with_preserved_rng_seed_r(s, ex) else {
    had_s <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE); old_s <- if (had_s) get(".Random.seed", envir = .GlobalEnv, inherits = FALSE) else NULL
    on.exit(if (had_s) assign(".Random.seed", old_s, envir = .GlobalEnv) else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv), add = TRUE)
    set.seed(as.integer(s)); force(ex)
  }
  nw_gmm <- if (k_cap >= 2L && exists("resolve_packera_workers", mode = "function")) resolve_packera_workers(64L, k_cap) else 1L
  fit_g <- function(g) rng_exec(as.integer(seed) + as.integer(g), tryCatch({
    bic_g <- mclust::mclustBIC(ord_coords, G = g, prior = mclust::priorControl(), verbose = FALSE)
    mclust::Mclust(ord_coords, x = bic_g, verbose = FALSE)
  }, error = function(e) NULL))
  fits <- if (nw_gmm > 1L && exists("packera_mclapply", mode = "function")) packera_mclapply(seq_len(k_cap), fit_g, mc.cores = nw_gmm, mc.preschedule = FALSE) else lapply(seq_len(k_cap), fit_g)
  bics <- vapply(fits, function(f) if (!is.null(f) && is.finite(f$bic)) as.numeric(f$bic) else -Inf, numeric(1))
  icls <- vapply(fits, function(f) {
    if (is.null(f) || !is.finite(f$bic)) return(-Inf)
    v_icl <- tryCatch(as.numeric(mclust::icl(f))[1L], error = function(e) NA_real_)
    if (is.finite(v_icl)) return(v_icl)
    if (!is.null(f$z) && is.matrix(f$z)) return(as.numeric(f$bic) + 2.0 * sum(f$z * log(pmax(f$z, 1e-300))))
    as.numeric(f$bic)
  }, numeric(1))
  if (!is.finite(bics[1L]) || max(bics[-1L], na.rm = TRUE) < (bics[1L] + 20.0) || max(icls[-1L], na.rm = TRUE) < (icls[1L] + 10.0)) {
    return(fail_ret("Unimodal_BIC_ICL_Gate"))
  }

  best_icl <- max(icls[-1L], na.rm = TRUE); tot_gain <- max(1e-6, best_icl - icls[1L]); g_sel <- which.max(icls[-1L]) + 1L
  if (k_cap >= 3L) for (g in 2L:(k_cap - 1L)) { if (!is.finite(icls[g]) || (icls[g] - icls[1L]) < 10.0) next; if (((best_icl - icls[g]) / tot_gain) < 0.08 || (best_icl - icls[g]) < 15.0) { g_sel <- g; break } }
  cl_cur <- as.integer(fits[[g_sel]]$classification)
  gd_mat <- if (requireNamespace("cluster", quietly = TRUE)) as.matrix(cluster::daisy(X_mix, metric = "gower")) else as.matrix(stats::dist(ord_coords))
  min_sz_std <- max(as.integer(min_n_default), as.integer(floor(0.04 * nrow(sub_g))))
  is_reass_g <- if (exists(".is_reassigned_passive_mask", mode = "function")) {
    .is_reassigned_passive_mask(sub_g)
  } else {
    r_g <- rep(FALSE, nrow(sub_g))
    if ("determiner_tier" %in% names(sub_g)) r_g <- r_g | (!is.na(sub_g$determiner_tier) & tolower(trimws(as.character(sub_g$determiner_tier))) == "reassigned_passive")
    if ("is_reassigned_inbound" %in% names(sub_g)) r_g <- r_g | (!is.na(sub_g$is_reassigned_inbound) & tolower(trimws(as.character(sub_g$is_reassigned_inbound))) %in% c("1", "1.0", "true", "t", "yes"))
    r_g
  }

  repeat {
    u_cl <- sort(unique(cl_cur)); if (length(u_cl) < 2L) break; merged_any <- FALSE
    cnts <- vapply(u_cl, function(c0) sum(cl_cur == c0), integer(1)); n_dem <- vapply(u_cl, function(c0) length(unique(deme_10k[cl_cur == c0])), integer(1))
    az_f <- vapply(u_cl, function(c0) .azonal_fidelity_frac(sub_g[cl_cur == c0, , drop = FALSE]), numeric(1))
    too_small <- which((n_dem < 2L) | (cnts < as.integer(min_n_azonal)) | ((cnts < min_sz_std) & (az_f < 0.70)))
    if (any(is_reass_g)) {
      nat_c <- vapply(u_cl, function(c0) sum(cl_cur == c0 & !is_reass_g), integer(1L))
      too_small <- sort(unique(c(too_small, which((nat_c < 4L) | ((nat_c / pmax(1.0, as.numeric(cnts))) < 0.50)))))
    }
    if (length(too_small) > 0L) {
      sm_c <- u_cl[too_small[which.min(cnts[too_small])]]; others <- setdiff(u_cl, sm_c)
      cl_cur[cl_cur == sm_c] <- others[which.min(vapply(others, function(oc) mean(gd_mat[cl_cur == sm_c, cl_cur == oc, drop = FALSE]), numeric(1)))]; merged_any <- TRUE
    } else {
      worst_ov <- -1.0; merge_pair <- NULL; has_hv <- exists("compute_nd_hypervolume_overlap", mode = "function")
      has_rl <- exists("compute_gaussian_ridgeline_ratio", mode = "function")
      for (a in seq_len(length(u_cl) - 1L)) for (b in seq(a + 1L, length(u_cl))) {
        i1 <- which(cl_cur == u_cl[a]); i2 <- which(cl_cur == u_cl[b])
        X1 <- ord_coords[i1, , drop = FALSE]; X2 <- ord_coords[i2, , drop = FALSE]
        rl_ab <- if (has_rl && nrow(X1) >= 3L && nrow(X2) >= 3L) compute_gaussian_ridgeline_ratio(nrow(X1) / nrow(ord_coords), colMeans(X1), stats::cov(X1), nrow(X2) / nrow(ord_coords), colMeans(X2), stats::cov(X2)) else 0.0
        bc_ab <- if (has_hv) compute_nd_hypervolume_overlap(X1, X2, n_mc = 400L, seed = seed, allow_mixture = FALSE)$BC_nd else NA_real_
        gd_ab <- mean(gd_mat[i1, i2, drop = FALSE]); geo_ab <- mean(d_geo_km[i1, i2, drop = FALSE])
        ov_sc <- max(c(if (is.finite(rl_ab)) rl_ab else 0.0, if (is.finite(bc_ab)) bc_ab else 0.0))
        hit_rl <- is.finite(rl_ab) && rl_ab >= as.numeric(ridgeline_merge_thresh)
        hit_bc <- is.finite(bc_ab) && bc_ab > as.numeric(bc_merge_thresh)
        hit_gd <- is.finite(gd_ab) && gd_ab < 0.16 && is.finite(geo_ab) && geo_ab < 15.0
        if ((hit_rl || hit_bc || hit_gd) && ov_sc > worst_ov) { worst_ov <- ov_sc; merge_pair <- c(u_cl[a], u_cl[b]) }
      }
      if (is.null(merge_pair) && length(u_cl) >= 2L) {
        sufs <- vapply(u_cl, function(c0) sub("^Ecotype_[0-9]+_[^_]+_", "", generate_descriptive_ecotype_label(sub_g[cl_cur == c0, , drop = FALSE], 1L)), character(1)); best_gd <- 0.28
        for (a in seq_len(length(u_cl) - 1L)) for (b in seq(a + 1L, length(u_cl))) if (sufs[a] == sufs[b]) { gd_ab <- mean(gd_mat[cl_cur == u_cl[a], cl_cur == u_cl[b], drop = FALSE]); if (is.finite(gd_ab) && gd_ab < best_gd) { best_gd <- gd_ab; merge_pair <- c(u_cl[a], u_cl[b]) } }
      }
      if (!is.null(merge_pair)) { cl_cur[cl_cur == merge_pair[2L]] <- merge_pair[1L]; merged_any <- TRUE }
    }
    if (!merged_any) break
  }

  u_fin <- sort(unique(cl_cur)); if (length(u_fin) < 2L) return(fail_ret("Collapsed_After_Overlap_Merge"))
  cl_clean <- match(cl_cur, u_fin); K_fin <- length(u_fin); obs_delta_icl <- icls[g_sel] - icls[1L]
  null_res <- if (exists("run_accessible_m_clustering_null", mode = "function")) {
    run_accessible_m_clustering_null(ord_coords, cbind(lon_v[idx_geo], lat_v[idx_geo]), g_sel = K_fin, obs_delta_icl = obs_delta_icl, env_dir = env_dir, num_cols = keep_num, B = 39L, seed = seed)
  } else list(delta_icl_obs = obs_delta_icl, delta_icl_q95 = 10.0, null_p = NA_real_, null_source = "Fallback_Threshold", passes = is.finite(obs_delta_icl) && obs_delta_icl > 10.0)
  if (!isTRUE(null_res$passes)) return(fail_ret(sprintf("Failed_Accessible_M_Null_DeltaICL=%.2f_Q95=%.2f", obs_delta_icl, ifelse(is.finite(null_res$delta_icl_q95), null_res$delta_icl_q95, NA_real_))))
  oof_bal <- .spatial_block_oof_ecotype_bal_acc(X_mix, cbind(lon_v[idx_geo], lat_v[idx_geo]), cl_clean, n_folds = 5L, seed = seed)
  if (!is.finite(oof_bal) || oof_bal < as.numeric(min_oof_bal_acc)) return(fail_ret(sprintf("Failed_Spatial_OOF_BalAcc=%s", ifelse(is.finite(oof_bal), sprintf("%.3f", oof_bal), "NA"))))

  # Generate unique descriptive genus-general regime names
  raw_lbls <- vapply(seq_len(K_fin), function(k) generate_descriptive_ecotype_label(sub_g[cl_clean == k, , drop = FALSE], k), character(1))
  if (any(duplicated(raw_lbls))) raw_lbls <- make.unique(raw_lbls, sep = "_v")

  out_lbls <- rep(NA_character_, n); assign_tier <- rep(NA_character_, n)
  out_lbls[idx_geo] <- raw_lbls[cl_clean]; assign_tier[idx_geo] <- "Fine_GPS_Core"

  # Project remaining fine-GPS (<= 1000 m) sheets (quarantined/noise sheets never entered fitting idx_geo)
  rem_geo <- setdiff(which(is.finite(lat_v) & is.finite(lon_v) & !is_nov_famd & ed_elig), idx_geo)
  if (length(rem_geo) > 0L) {
    X_anc_num <- as.matrix(X_mix[, keep_num, drop = FALSE])
    mu_a <- colMeans(X_anc_num, na.rm = TRUE); sd_a <- pmax(apply(X_anc_num, 2L, stats::sd, na.rm = TRUE), 1e-8); sd_a[!is.finite(sd_a)] <- 1.0
    c_mat <- do.call(rbind, lapply(seq_len(K_fin), function(k) colMeans(scale(X_anc_num, center = mu_a, scale = sd_a)[cl_clean == k, , drop = FALSE])))
    X_rem_mat <- do.call(cbind, lapply(keep_num, function(cc) suppressWarnings(as.numeric(df[[cc]][rem_geo]))))
    ok_rem <- which(rowMeans(is.finite(X_rem_mat)) >= 0.50)
    if (length(ok_rem) > 0L) {
      X_rem_imp <- X_rem_mat[ok_rem, , drop = FALSE]
      for (cj in seq_along(keep_num)) { na_j <- !is.finite(X_rem_imp[, cj]); if (any(na_j)) X_rem_imp[na_j, cj] <- stats::median(X_mix[[keep_num[cj]]], na.rm = TRUE) }
      X_rem_z <- scale(X_rem_imp, center = mu_a, scale = sd_a)
      for (rj in seq_along(ok_rem)) { ri <- rem_geo[ok_rem[rj]]; out_lbls[ri] <- raw_lbls[which.min(apply(c_mat, 1L, function(mu) mean((X_rem_z[rj, ] - mu)^2)))]; assign_tier[ri] <- if (quar_v[ri]) "Passive_Quarantined" else "Fine_GPS_Core" }
    }
  }

  # Coarse sheets (> 1000 m) remain unassigned NA (SGMC, outcrop_class, and habitat_text_class are strictly reserved for blind post-hoc corroboration)
  list(
    accepted = TRUE, k_opt = K_fin, labels = out_lbls, assignment_tier = assign_tier,
    reason = "Accepted_FAMD_GMM_AccessibleMNull_SpatialOOF", famd_coords = ord_coords, famd_idx = idx_geo,
    metrics = list(
      n_dims = n_dims, var_nd_pct = var_nd, delta_bic = round(bics[g_sel] - bics[1L], 2), delta_icl = round(obs_delta_icl, 2),
      delta_icl_null_q95 = null_res$delta_icl_q95, delta_icl_null_p = null_res$null_p, null_source = null_res$null_source,
      spatial_oof_bal_acc = round(if (is.finite(oof_bal)) oof_bal else NA_real_, 4),
      cat_predictors = keep_cat, num_predictors = keep_num
    )
  )
}
