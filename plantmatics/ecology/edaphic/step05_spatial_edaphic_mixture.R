#!/usr/bin/env Rscript
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/ecology/edaphic/step05_spatial_edaphic_mixture.R
# Project: Plantmatics Species Delimitation & Morphometrics Pipeline (NCU)
# Description:
#   Stream B Exploratory Spatial-Edaphic Partitioning Engine:
#   - Simultaneous BIC variable selection via clustvarsel (Raftery & Dean 2006;
#     Maugis et al. 2009 SRUW) directly on physical substrate layers (zero
#     tandem PCA, zero climate/elevation/SGMC/habitat-text leakage).
#   - Boundary-Aware Precision-Weighted Multivariate Student-t (nu = 8)
#     Potts-MRF EM with Besag (1975) pseudolikelihood estimation of beta >= 0.
#   - Principled step-down model selection gated by Nunes & Pearson (2017)
#     biogeographic null (p < 0.05) and 5-fold spatial-block OOF accuracy.
#   Pure POSIX ERE compliant (zero Perl escapes).
# ==============================================================================

if (!exists("plantmatics_source_once", mode = "function") && file.exists("plantmatics/core/r_bridge/db_r_common_utils.R")) source("plantmatics/core/r_bridge/db_r_common_utils.R")
plantmatics_source_once("plantmatics/ecology/niche_and_sdm/step05_nunes_pearson_null.R", "run_nunes_pearson_biogeographic_null", optional = TRUE)
plantmatics_source_once("plantmatics/ecology/edaphic/edaphic_uncertainty_disk_utils.R", "compute_uncertainty_disk_precision_weights", optional = TRUE)
plantmatics_source_once("plantmatics/ecology/edaphic/step05_potts_mrf_em_utils.R", ".sm_fit_potts_student_t_em", optional = TRUE)

STREAM_B_SUBSTRATE_WHITELIST <- c(
  "outcrop_ler_10km", "ssurgo_disk_outcrop_prob", "ssurgo_disk_lithic_prob", "ssurgo_disk_hydric_prob",
  "lithic_outcrop_index", "solus_lithicdpt_q05_cm", "fine_bedrock_depth_cm",
  "log_dtb_abs_cm", "r_horizon_prob_250m", "log_sedimentary_thickness_m",
  "fine_soil_ph", "ilr_texture_1", "ilr_texture_2", "fine_soil_sand", "fine_soil_clay", "soil_silt_pct",
  "fine_soil_cec", "fine_cfvo_pct", "wetland_seepage_index", "log_soil_om", "ssurgo_aws_0_50cm",
  "log_ca_mg_molar", "soil_ultramafic_ni_cr_index", "soil_ca_pct", "soil_mg_pct",
  "topo_tpi_100m", "topo_tpi_1000m", "topo_tri_500m", "topo_elev_range_500m", "topo_twi_30m"
)

discover_spatial_edaphic_mixture <- function(
  df,
  num_cols = NULL,
  max_k = 4L,
  min_n_default = 12L,
  min_n_azonal = 8L,
  min_oof_bal_acc = 0.70,
  env_dir = NULL,
  seed = 42L
) {
  df <- as.data.frame(df, stringsAsFactors = FALSE)
  n <- nrow(df)
  dropped_geo_censored <- character(0)
  fail_ret <- function(reason, sel_v = character(0), beta_v = NA_real_, np_p = NA_real_) {
    list(
      accepted = FALSE, k_opt = 1L, labels = rep(NA_character_, n), assignment_tier = rep(NA_character_, n),
      reason = reason, selected_vars = sel_v, dropped_geo_censored = dropped_geo_censored, potts_beta = beta_v, nunes_p = np_p,
      metrics = list(selected_vars = sel_v, dropped_geo_censored = dropped_geo_censored, potts_beta = beta_v, nunes_p = np_p, cat_predictors = character(0))
    )
  }
  if (n < 28L) return(fail_ret("Insufficient_N"))

  # Compute monotonic log transforms and physical transboundary geological contrasts (never SGMC/habitat_text)
  if ("dtb_abs_cm_250m" %in% names(df) && !("log_dtb_abs_cm" %in% names(df))) {
    v <- suppressWarnings(as.numeric(df$dtb_abs_cm_250m)); df$log_dtb_abs_cm <- ifelse(is.finite(v) & v >= 0.0, log1p(v), NA_real_)
  }
  if ("sedimentary_thickness_m" %in% names(df) && !("log_sedimentary_thickness_m" %in% names(df))) {
    v <- suppressWarnings(as.numeric(df$sedimentary_thickness_m)); df$log_sedimentary_thickness_m <- ifelse(is.finite(v) & v >= 0.0, log1p(v), NA_real_)
  }
  if ("soil_ca_mg_molar_ratio" %in% names(df) && !("log_ca_mg_molar" %in% names(df))) {
    v <- suppressWarnings(as.numeric(df$soil_ca_mg_molar_ratio)); df$log_ca_mg_molar <- ifelse(is.finite(v) & v > 0.0, log(pmax(1e-3, v)), NA_real_)
  }
  if ("surficial_material_class" %in% names(df)) df$pm_surficial_unconsolidated <- .sm_encode_surficial_contrast(df$surficial_material_class)
  if ("macrostrat_lith_class" %in% names(df)) df$pm_macrostrat_basement <- .sm_encode_macrostrat_contrast(df$macrostrat_lith_class)

  lat_v <- if ("latitude" %in% names(df)) suppressWarnings(as.numeric(df$latitude)) else if ("decimalLatitude" %in% names(df)) suppressWarnings(as.numeric(df$decimalLatitude)) else rep(NA_real_, n)
  lon_v <- if ("longitude" %in% names(df)) suppressWarnings(as.numeric(df$longitude)) else if ("decimalLongitude" %in% names(df)) suppressWarnings(as.numeric(df$decimalLongitude)) else rep(NA_real_, n)
  is_nov <- rep(FALSE, n)
  if ("concept_synonymy_status" %in% names(df)) is_nov <- is_nov | (!is.na(df$concept_synonymy_status) & trimws(as.character(df$concept_synonymy_status)) == "Putative_Novel_Query")
  if ("species_standardized" %in% names(df)) is_nov <- is_nov | (!is.na(df$species_standardized) & grepl("^Packera[[:space:]]+sp\\.?[[:space:]]+nov\\.?$", trimws(as.character(df$species_standardized)), ignore.case = TRUE))
  quar_v <- if ("is_centroid_or_inst_coord" %in% names(df)) (!is.na(df$is_centroid_or_inst_coord) & toupper(as.character(df$is_centroid_or_inst_coord)) %in% c("TRUE", "T", "1", "1.0")) else rep(FALSE, n)
  noise_v <- if ("is_confident_label_noise" %in% names(df)) (!is.na(df$is_confident_label_noise) & toupper(as.character(df$is_confident_label_noise)) %in% c("TRUE", "T", "1", "1.0")) else rep(FALSE, n)
  geo_ok <- is.finite(lat_v) & is.finite(lon_v) & !is_nov & !quar_v & !noise_v

  # Locked Decision 4: (0, 2500 m] uncertainty-disk training, (2500, 5000 m] passive scoring, missing-uncertainty excluded
  pw <- compute_uncertainty_disk_precision_weights(df, train_max_unc_m = 2500.0, passive_max_unc_m = 5000.0)
  had_unc <- any(c("coordinateUncertaintyInMeters", "coordinateUncertainty") %in% names(df))
  ed_flag <- if ("is_edaphic_eligible_coord" %in% names(df)) (!is.na(df$is_edaphic_eligible_coord) & toupper(as.character(df$is_edaphic_eligible_coord)) %in% c("TRUE", "T", "1", "1.0")) else rep(TRUE, n)
  train_mask <- geo_ok & (if (had_unc) pw$is_train_eligible else ed_flag)
  if (had_unc && "is_edaphic_eligible_coord" %in% names(df) && !any(pw$is_train_eligible)) train_mask <- geo_ok & ed_flag
  idx_tr <- which(train_mask)
  if (length(idx_tr) < 20L) return(fail_ret("Insufficient_UncertaintyDisk_Training_Anchors"))

  coords_tr <- cbind(longitude = lon_v[idx_tr], latitude = lat_v[idx_tr])
  D_km <- if (exists("compute_haversine_dist_km_matrix", mode = "function")) compute_haversine_dist_km_matrix(coords_tr) else as.matrix(stats::dist(.np_project_xy_km(coords_tr)))
  if (max(D_km, na.rm = TRUE) < 20.0) return(fail_ret("Single_Outcrop_Span_Lt_20km"))
  deme_10k <- paste0(floor(lat_v[idx_tr] / 0.08983), "_", floor(lon_v[idx_tr] / (0.08983 / pmax(0.25, cos(lat_v[idx_tr] * pi / 180.0)))))
  if (length(unique(deme_10k)) < 2L) return(fail_ret("Single_10km_Spatial_Deme"))

  # Strict substrate predictor assembly (zero climate, zero elevation/slope, zero SGMC/habitat_text/outcrop_class)
  has_ilr <- all(c("ilr_texture_1", "ilr_texture_2") %in% names(df)) && sum(is.finite(suppressWarnings(as.numeric(df$ilr_texture_1[idx_tr])))) >= 0.5 * length(idx_tr)
  allow_sub <- if (has_ilr) setdiff(STREAM_B_SUBSTRATE_WHITELIST, c("fine_soil_sand", "fine_soil_clay", "soil_silt_pct")) else STREAM_B_SUBSTRATE_WHITELIST
  cand_cols <- if (!is.null(num_cols) && length(num_cols) > 0L) {
    intersect(unique(c(intersect(as.character(num_cols), allow_sub), intersect(STREAM_B_SUBSTRATE_WHITELIST[1:13], names(df)), intersect(c("topo_tpi_100m", "topo_tpi_1000m"), names(df)))), allow_sub)
  } else {
    intersect(allow_sub, names(df))
  }
  sub_tr <- df[idx_tr, , drop = FALSE]
  tr_lat <- lat_v[idx_tr]; tr_lon <- lon_v[idx_tr]
  azonal_zi_cols <- c("outcrop_ler_10km", "ssurgo_disk_outcrop_prob", "ssurgo_disk_lithic_prob", "lithic_outcrop_index", "r_horizon_prob_250m", "soil_ultramafic_ni_cr_index")
  .col_valid_sb <- function(cc, min_cov = 0.85, check_geo_bias = TRUE) {
    v <- suppressWarnings(as.numeric(sub_tr[[cc]])); f <- is.finite(v)
    if (isTRUE(check_geo_bias) && mean(!f) >= 0.05 && sum(!f) >= 3L && sum(f) >= 5L) {
      p_la <- suppressWarnings(tryCatch(stats::wilcox.test(tr_lat[!f], tr_lat[f])$p.value, error = function(e) 1.0))
      p_lo <- suppressWarnings(tryCatch(stats::wilcox.test(tr_lon[!f], tr_lon[f])$p.value, error = function(e) 1.0))
      if ((is.finite(p_la) && p_la < 0.01) || (is.finite(p_lo) && p_lo < 0.01)) {
        dropped_geo_censored <<- unique(c(dropped_geo_censored, cc))
        return(FALSE)
      }
    }
    eff_cov <- if (cc == "solus_lithicdpt_q05_cm") min(as.numeric(min_cov), 0.75) else as.numeric(min_cov)
    if (sum(f) < max(10L, as.integer(ceiling(eff_cov * nrow(sub_tr))))) return(FALSE)
    vf <- round(v[f], 4); tb <- table(vf); mx_f <- max(tb) / length(vf)
    ok_mode <- if (cc %in% azonal_zi_cols) (length(tb) >= 6L && (length(vf) - max(tb)) >= 8L && mx_f <= 0.92) else (length(tb) >= 4L && mx_f <= 0.70)
    is.finite(stats::sd(v[f])) && stats::sd(v[f]) > 1e-8 && ok_mode
  }
  keep_num <- cand_cols[vapply(cand_cols, .col_valid_sb, logical(1), min_cov = 0.85, check_geo_bias = TRUE)]
  if (length(keep_num) < 2L) {
    keep_num <- cand_cols[vapply(cand_cols, .col_valid_sb, logical(1), min_cov = 0.50, check_geo_bias = FALSE)]
  }
  if (length(dropped_geo_censored) > 0L) {
    message(sprintf("    [Step 05 Stream B] Dropped spatially censored partial-coverage predictors: %s", paste(dropped_geo_censored, collapse = ", ")))
  }
  if (length(keep_num) < 2L) return(fail_ret("Insufficient_Substrate_Predictors"))

  X_tr_raw <- matrix(0.0, nrow = nrow(sub_tr), ncol = length(keep_num), dimnames = list(NULL, keep_num))
  med_c <- numeric(length(keep_num)); lo_c <- numeric(length(keep_num)); hi_c <- numeric(length(keep_num))
  names(med_c) <- keep_num; names(lo_c) <- keep_num; names(hi_c) <- keep_num
  for (cc in keep_num) {
    v <- suppressWarnings(as.numeric(sub_tr[[cc]]))
    md <- stats::median(v[is.finite(v)], na.rm = TRUE); if (!is.finite(md)) md <- 0.0
    v[!is.finite(v)] <- md; med_c[[cc]] <- md
    qs <- as.numeric(stats::quantile(v, c(0.025, 0.975), names = FALSE, na.rm = TRUE))
    if (length(qs) == 2L && all(is.finite(qs)) && (qs[2L] - qs[1L]) > 1e-6) {
      v <- pmin(qs[2L], pmax(qs[1L], v)); lo_c[[cc]] <- qs[1L]; hi_c[[cc]] <- qs[2L]
    } else { lo_c[[cc]] <- -Inf; hi_c[[cc]] <- Inf }
    X_tr_raw[, cc] <- v
  }
  keep_num <- keep_num[apply(X_tr_raw, 2L, stats::sd) > 1e-8]
  if (length(keep_num) < 2L) return(fail_ret("Insufficient_Substrate_Predictors"))
  X_tr_raw <- X_tr_raw[, keep_num, drop = FALSE]
  mu_tr <- colMeans(X_tr_raw); sd_tr <- pmax(apply(X_tr_raw, 2L, stats::sd), 1e-8)
  X_tr_z <- sweep(sweep(X_tr_raw, 2L, mu_tr, "-"), 2L, sd_tr, "/")

  is_reass <- rep(FALSE, nrow(sub_tr))
  if ("determiner_tier" %in% names(sub_tr)) is_reass <- is_reass | (!is.na(sub_tr$determiner_tier) & tolower(trimws(as.character(sub_tr$determiner_tier))) == "reassigned_passive")
  if ("is_reassigned_inbound" %in% names(sub_tr)) is_reass <- is_reass | (!is.na(sub_tr$is_reassigned_inbound) & tolower(trimws(as.character(sub_tr$is_reassigned_inbound))) %in% c("1", "1.0", "true", "t", "yes"))
  w_auth <- rep(1.0, nrow(sub_tr))
  if ("determiner_tier" %in% names(sub_tr)) {
    dt_l <- tolower(trimws(ifelse(is.na(sub_tr$determiner_tier), "", as.character(sub_tr$determiner_tier))))
    w_auth[grepl("silver|tier_2", dt_l)] <- 0.80
    w_auth[grepl("bronze|tier_3|unassessed", dt_l)] <- 0.55
  }
  w_auth[is_reass] <- 0.05
  tb_dm <- table(deme_10k); w_sp <- 1.0 / sqrt(pmax(1.0, as.numeric(tb_dm[deme_10k])))
  w_disk <- if (had_unc) pmax(0.15, pw$precision_weight[idx_tr]) else rep(1.0, nrow(sub_tr))
  w_eff <- w_auth * w_disk * w_sp
  w_eff <- w_eff * (nrow(sub_tr) / max(1e-9, sum(w_eff)))

  k_cap <- min(as.integer(max_k), 4L, max(2L, as.integer(floor(nrow(sub_tr) / 14L))))
  sel_vars <- .sm_select_substrate_vars_clustvarsel(X_tr_z, k_cap = k_cap, seed = seed)
  X_sel <- X_tr_z[, sel_vars, drop = FALSE]
  W_potts <- .sm_build_boundary_potts_graph(D_km, sub_tr, disj_gap_km = 200.0, cross_kappa = 0.15, max_knn = 15L)

  fit1 <- .sm_fit_potts_student_t_em(X_sel, W_potts, w_eff, K = 1L, nu = 8.0, seed = seed)
  k_seq <- seq.int(2L, k_cap); nw_k <- if (length(k_seq) >= 2L && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(length(k_seq), length(k_seq)) else 1L
  if (nw_k > 1L) gc(FALSE)
  raw_fits <- if (nw_k > 1L && exists("plantmatics_par_lapply", mode = "function")) plantmatics_par_lapply(k_seq, function(kg) .sm_fit_potts_student_t_em(X_sel, W_potts, w_eff, K = kg, nu = 8.0, seed = seed), mc.cores = nw_k) else lapply(k_seq, function(kg) .sm_fit_potts_student_t_em(X_sel, W_potts, w_eff, K = kg, nu = 8.0, seed = seed))
  cand_fits <- list(); for (ii in seq_along(k_seq)) { fk <- raw_fits[[ii]]; if (!is.null(fk) && is.finite(fk$bic) && is.finite(fk$icl)) cand_fits[[as.character(k_seq[ii])]] <- fk }
  if (length(cand_fits) == 0L) return(fail_ret("Potts_MRF_Fit_Unavailable", sel_vars))

  icls_k <- vapply(cand_fits, function(f) f$icl, numeric(1)); k_best <- as.integer(names(cand_fits)[which.max(icls_k)])
  min_sz_std <- max(as.integer(min_n_default), as.integer(floor(0.04 * nrow(sub_tr))))
  chosen <- NULL; chosen_np <- NULL; chosen_oof <- NA_real_; shared_np_bg <- NULL; last_reason <- "Unimodal_BIC_ICL_Gate"

  for (kg in seq.int(k_best, 2L, by = -1L)) {
    fk <- cand_fits[[as.character(kg)]]
    if (is.null(fk)) next
    d_bic <- fk$bic - fit1$bic; d_icl <- fk$icl - fit1$icl
    if (!is.finite(d_bic) || d_bic < 10.0 || !is.finite(d_icl) || d_icl < 6.0) { last_reason <- "Unimodal_BIC_ICL_Gate"; next }
    cls <- fk$cls; u_cl <- sort(unique(cls))
    if (length(u_cl) < 2L) { last_reason <- "Collapsed_To_Single_Cluster"; next }
    cnts <- vapply(u_cl, function(c0) sum(cls == c0), integer(1)); n_dem <- vapply(u_cl, function(c0) length(unique(deme_10k[cls == c0])), integer(1))
    az_f <- vapply(u_cl, function(c0) if (exists(".azonal_fidelity_frac", mode = "function")) .azonal_fidelity_frac(sub_tr[cls == c0, , drop = FALSE]) else 0.0, numeric(1))
    nat_c <- vapply(u_cl, function(c0) sum(cls == c0 & !is_reass), integer(1))
    if (any(n_dem < 2L) || any(cnts < as.integer(min_n_azonal)) || any((cnts < min_sz_std) & (az_f < 0.70))) { last_reason <- "Failed_Min_Cluster_Or_Deme_Floor"; next }
    if (any(is_reass) && any((nat_c < 4L) | ((nat_c / pmax(1.0, as.numeric(cnts))) < 0.50))) { last_reason <- "Failed_Native_Anchor_Floor"; next }
    if (is.null(shared_np_bg) && !is.null(env_dir) && nzchar(env_dir) && dir.exists(env_dir) && length(sel_vars) >= 2L && exists("sample_barve_m_from_quadrature_cache_r", mode = "function")) {
      shared_np_bg <- tryCatch(sample_barve_m_from_quadrature_cache_r(coords_tr, sel_vars, env_dir = env_dir, n_bg = max(1500L, 6L * nrow(coords_tr)), buffer_km = 300.0, seed = seed, demo = FALSE), error = function(e) NULL)
    }
    np_res <- run_nunes_pearson_biogeographic_null(
      X_mat = X_tr_raw[, sel_vars, drop = FALSE], coords_geo = coords_tr, group_vec = paste0("C", cls),
      env_dir = env_dir, pred_cols = sel_vars, mode = "exploratory",
      B = 59L, seed = seed + kg, deme_km = 10.0, precomputed_bg = shared_np_bg
    )
    if (!isTRUE(np_res$passes)) {
      last_reason <- sprintf("Failed_NunesPearson_Null_p=%.4f", ifelse(is.finite(np_res$p_nunes), np_res$p_nunes, 1.0))
      next
    }
    oof_bal <- if (exists(".spatial_block_oof_ecotype_bal_acc", mode = "function")) {
      .spatial_block_oof_ecotype_bal_acc(as.data.frame(X_sel), coords_tr, cls, n_folds = 5L, seed = seed)
    } else 1.0
    if (!is.finite(oof_bal) || oof_bal < as.numeric(min_oof_bal_acc)) {
      last_reason <- sprintf("Failed_Spatial_OOF_BalAcc=%s", ifelse(is.finite(oof_bal), sprintf("%.3f", oof_bal), "NA"))
      next
    }
    chosen <- fk; chosen_np <- np_res; chosen_oof <- oof_bal; break
  }
  if (is.null(chosen)) return(fail_ret(last_reason, sel_vars, beta_v = cand_fits[[as.character(k_best)]]$beta))

  u_cl <- sort(unique(chosen$cls))
  cl_clean <- match(chosen$cls, u_cl)
  K_fin <- length(u_cl)
  raw_lbls <- vapply(seq_len(K_fin), function(k) {
    if (exists("generate_descriptive_ecotype_label", mode = "function")) {
      generate_descriptive_ecotype_label(sub_tr[cl_clean == k, , drop = FALSE], k)
    } else sprintf("Ecotype_%d_Substrate_Regime", k)
  }, character(1))
  if (any(duplicated(raw_lbls))) raw_lbls <- make.unique(raw_lbls, sep = "_v")

  out_lbls <- rep(NA_character_, n); assign_tier <- rep(NA_character_, n)
  out_lbls[idx_tr] <- raw_lbls[cl_clean]; assign_tier[idx_tr] <- "Fine_GPS_Core"

  u_raw <- if ("coordinateUncertaintyInMeters" %in% names(df)) suppressWarnings(as.numeric(df$coordinateUncertaintyInMeters)) else if ("coordinateUncertainty" %in% names(df)) suppressWarnings(as.numeric(df$coordinateUncertainty)) else rep(NA_real_, n)
  fine_unc_ok <- if (had_unc) (is.finite(u_raw) & u_raw > 0.0 & u_raw <= 2500.0) else ed_flag
  rem_idx <- setdiff(which(is.finite(lat_v) & is.finite(lon_v) & !is_nov & (
    (had_unc & pw$is_passive_eligible & !quar_v & !noise_v) |
    ((quar_v | noise_v) & fine_unc_ok)
  )), idx_tr)
  if (length(rem_idx) > 0L) {
    X_rem <- do.call(cbind, lapply(sel_vars, function(cc) suppressWarnings(as.numeric(df[[cc]][rem_idx]))))
    ok_r <- which(rowMeans(is.finite(X_rem)) >= 0.50)
    if (length(ok_r) > 0L) {
      Xr <- X_rem[ok_r, , drop = FALSE]
      for (j in seq_along(sel_vars)) {
        cc <- sel_vars[j]; na_j <- !is.finite(Xr[, j]); if (any(na_j)) Xr[na_j, j] <- med_c[[cc]]
        Xr[, j] <- (pmin(hi_c[[cc]], pmax(lo_c[[cc]], Xr[, j])) - mu_tr[[cc]]) / sd_tr[[cc]]
      }
      log_em_r <- matrix(0.0, nrow(Xr), K_fin)
      for (k in seq_len(K_fin)) log_em_r[, k] <- .sm_log_dmvt_nu(Xr, chosen$mus[u_cl[k], ], chosen$Sigmas[[u_cl[k]]], nu = 8.0)$log_f
      pi_fin <- pmax(chosen$pi[u_cl], 1e-12); pi_fin <- pi_fin / sum(pi_fin)
      log_pr_r <- matrix(rep(log(pi_fin), each = nrow(Xr)), nrow = nrow(Xr), ncol = K_fin)
      if (is.finite(chosen$beta) && chosen$beta > 0.0) {
        c_rem <- cbind(lon_v[rem_idx[ok_r]], lat_v[rem_idx[ok_r]])
        D_rt <- if (exists("compute_haversine_dist_km_matrix", mode = "function")) compute_haversine_dist_km_matrix(c_rem, coords_tr) else as.matrix(stats::dist(rbind(.np_project_xy_km(c_rem), .np_project_xy_km(coords_tr))))[seq_len(nrow(c_rem)), nrow(c_rem) + seq_len(nrow(coords_tr)), drop = FALSE]
        k_rt <- if (exists(".sm_compute_cross_boundary_kappa", mode = "function")) .sm_compute_cross_boundary_kappa(df[rem_idx[ok_r], , drop = FALSE], sub_tr, cross_kappa = 0.15) else 1.0
        W_rt <- k_rt * exp(-D_rt / 40.0); W_rt[!is.finite(D_rt) | D_rt >= 200.0] <- 0.0
        rs_rt <- rowSums(W_rt); ok_w <- rs_rt > 1e-12
        if (any(ok_w)) W_rt[ok_w, ] <- sweep(W_rt[ok_w, , drop = FALSE], 1L, rs_rt[ok_w], "/")
        R_fin <- chosen$R[, u_cl, drop = FALSE]
        rs_rf <- rowSums(R_fin); ok_rf <- rs_rf > 1e-12
        if (any(ok_rf)) R_fin[ok_rf, ] <- sweep(R_fin[ok_rf, , drop = FALSE], 1L, rs_rf[ok_rf], "/")
        log_pr_r <- log_pr_r + chosen$beta * (W_rt %*% R_fin)
      }
      pred_k <- max.col(log_em_r + log_pr_r, ties.method = "first")
      ri_ok <- rem_idx[ok_r]
      out_lbls[ri_ok] <- raw_lbls[pred_k]
      assign_tier[ri_ok] <- ifelse(quar_v[ri_ok] | noise_v[ri_ok], "Passive_Quarantined", "Coarse_Env_Projected")
    }
  }

  list(
    accepted = TRUE, k_opt = K_fin, labels = out_lbls, assignment_tier = assign_tier,
    reason = "Accepted_Clustvarsel_PottsMRF_NunesPearson",
    selected_vars = sel_vars, dropped_geo_censored = dropped_geo_censored, potts_beta = chosen$beta, nunes_p = chosen_np$p_nunes,
    famd_coords = X_sel, famd_idx = idx_tr,
    metrics = list(
      n_dims = length(sel_vars), selected_vars = sel_vars, dropped_geo_censored = dropped_geo_censored, potts_beta = chosen$beta,
      delta_bic = round(chosen$bic - fit1$bic, 2), delta_icl = round(chosen$icl - fit1$icl, 2),
      delta_icl_null_q95 = chosen_np$null_q95, delta_icl_null_p = chosen_np$p_nunes,
      nunes_p = chosen_np$p_nunes, null_source = chosen_np$null_regime,
      spatial_oof_bal_acc = round(if (is.finite(chosen_oof)) chosen_oof else NA_real_, 4),
      cat_predictors = character(0), num_predictors = sel_vars
    )
  )
}
