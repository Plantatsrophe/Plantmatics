# ==============================================================================
# Module: plantmatics/genomics/phylo/step06_spatial_landscape_genomics.R
# Project: Plantmatics | Affiliation: UNC-Chapel Hill Herbarium (NCU)
# Small-n guardrails, species-conditioned MLPE mixed models + Moran Spectral
# Randomization (MSR), dbMEM partial RDA, and Laplacian IBD-residual migration.
# ==============================================================================

if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)

if (!exists("fit_mlpe_gls_r", mode = "function")) {
  if (exists("plantmatics_source_once", mode = "function")) plantmatics_source_once("plantmatics/genomics/phylo/step06_msr_mlpe_utils.R", "fit_mlpe_gls_r") else if (file.exists("plantmatics/genomics/phylo/step06_msr_mlpe_utils.R")) source("plantmatics/genomics/phylo/step06_msr_mlpe_utils.R")
}

.haversine_km_mat <- function(lat, lon) {
  if (exists("packera_haversine_km", mode = "function")) { dmat <- packera_haversine_km(lat, lon, pairwise = TRUE, earth_radius_km = 6371.0088); diag(dmat) <- 0.0; return(dmat) }
  n <- length(lat); dmat <- matrix(0.0, nrow = n, ncol = n); rlat <- lat * pi / 180.0; rlon <- lon * pi / 180.0
  for (i in seq_len(n - 1L)) for (j in (i + 1L):n) {
    a <- sin((rlat[j] - rlat[i]) / 2)^2 + cos(rlat[i]) * cos(rlat[j]) * sin((rlon[j] - rlon[i]) / 2)^2
    dkm <- 2.0 * 6371.0088 * asin(min(1.0, sqrt(max(0.0, a)))); dmat[i, j] <- dkm; dmat[j, i] <- dkm
  }
  dmat
}

.filter_step06_valid_geo_idx <- function(pass_df, lat, lon, db_path = "") {
  n <- length(lat); if (n == 0L) return(integer(0))
  valid <- is.finite(lat) & is.finite(lon) & lat >= -90.0 & lat <= 90.0 & lon >= -180.0 & lon <= 180.0 &
    !(lat > -1e-4 & lat < 1e-4 & lon > -1e-4 & lon < 1e-4) & !(lat > 15.0 & lon > 40.0)
  if ("is_centroid_or_inst_coord" %in% names(pass_df)) {
    cf <- pass_df$is_centroid_or_inst_coord
    valid <- valid & !(if (exists("coerce_bool_vec_r", mode = "function")) coerce_bool_vec_r(cf, n = n) else if (is.logical(cf)) !is.na(cf) & cf else tolower(trimws(as.character(cf))) %in% c("1", "true", "t", "yes"))
  }
  for (ucol in intersect(c("coordinateUncertainty", "coordinateUncertaintyInMeters"), names(pass_df))) {
    uv <- suppressWarnings(as.numeric(pass_df[[ucol]])); valid <- valid & (is.na(uv) | !is.finite(uv) | uv <= 10000.0)
  }
  if ("anchor_tier_source" %in% names(pass_df)) valid <- valid & (is.na(pass_df$anchor_tier_source) | as.character(pass_df$anchor_tier_source) != "Passive_Type_Uncertain_Coord")
  cats <- if ("catalogNumber" %in% names(pass_df)) trimws(as.character(pass_df$catalogNumber)) else rep("", n)
  cats[is.na(cats)] <- ""; u_cats <- unique(cats[nzchar(cats)])
  if (length(u_cats) > 0L && !is.null(db_path) && nzchar(db_path) && file.exists(db_path) && requireNamespace("DBI", quietly = TRUE) && requireNamespace("RSQLite", quietly = TRUE)) {
    conn <- if (exists("connect_packera_db", mode = "function")) tryCatch(connect_packera_db(db_path = db_path, read_only = TRUE, demo = FALSE), error = function(e) NULL) else NULL
    if (!is.null(conn)) {
      v_cols <- tryCatch(DBI::dbGetQuery(conn, "PRAGMA table_info(vouchers);")$name, error = function(e) character(0))
      q_c <- paste(vapply(u_cats, function(s) as.character(DBI::dbQuoteString(conn, s)), character(1)), collapse = ", ")
      if ("is_centroid_or_inst_coord" %in% v_cols) {
        bad_v <- tryCatch(DBI::dbGetQuery(conn, sprintf("SELECT catalogNumber FROM vouchers WHERE is_centroid_or_inst_coord = 1 AND catalogNumber IN (%s);", q_c))$catalogNumber, error = function(e) character(0))
        if (length(bad_v) > 0L) valid <- valid & !(cats %in% trimws(as.character(bad_v)))
      }
      u_db <- intersect(c("coordinateUncertainty", "coordinateUncertaintyInMeters"), v_cols)
      if (length(u_db) > 0L) {
        bad_u <- tryCatch(DBI::dbGetQuery(conn, sprintf("SELECT catalogNumber FROM vouchers WHERE %s > 10000 AND catalogNumber IN (%s);", u_db[1L], q_c))$catalogNumber, error = function(e) character(0))
        if (length(bad_u) > 0L) valid <- valid & !(cats %in% trimws(as.character(bad_u)))
      }
      tryCatch(DBI::dbDisconnect(conn), error = function(e) NULL)
    }
  }
  inst_lat <- c(35.9108, 36.0014, 35.7877, 40.8623, 42.3785, 38.8889, 38.6128, 41.8663, 39.9571, 32.7397, 30.2850, 43.0742, 44.9845, 35.9544, 33.9480, 37.2707, 30.4133, 40.4433, 39.5097, 42.8186, 45.3920, 45.5569, 43.6677)
  inst_lon <- c(-79.0505, -78.9382, -78.6703, -73.8803, -71.1160, -77.0260, -90.2594, -87.6170, -75.1714, -97.3631, -97.7340, -89.4012, -93.1832, -83.9295, -83.3773, -76.7153, -91.1800, -79.9496, -84.7345, -103.0005, -75.7160, -73.5575, -79.3948)
  for (i in which(valid & !nzchar(cats))) {
    d_i <- if (exists("packera_haversine_km", mode = "function")) packera_haversine_km(lat[i], lon[i], inst_lat, inst_lon, earth_radius_km = 6371.0088) else {
      a <- sin((inst_lat - lat[i]) * pi / 360.0)^2 + cos(lat[i] * pi / 180.0) * cos(inst_lat * pi / 180.0) * sin((inst_lon - lon[i]) * pi / 360.0)^2
      2.0 * 6371.0088 * asin(pmin(1.0, sqrt(pmax(0.0, a))))
    }
    if (min(d_i) <= 0.25) valid[i] <- FALSE
  }
  which(valid)
}

.zscore_vec <- function(v) { sd_v <- stats::sd(v, na.rm = TRUE); if (!is.finite(sd_v) || sd_v <= 1e-12) rep(0.0, length(v)) else (v - mean(v, na.rm = TRUE)) / sd_v }

.standardize_feature_mat <- function(mat) {
  out <- as.matrix(mat); storage.mode(out) <- "numeric"
  for (j in seq_len(ncol(out))) {
    fin <- is.finite(out[, j])
    if (sum(fin) >= 2L && stats::sd(out[fin, j]) > 1e-9) {
      out[fin, j] <- (out[fin, j] - mean(out[fin, j])) / stats::sd(out[fin, j]); out[!fin, j] <- 0.0
    } else out[, j] <- 0.0
  }
  out
}

.scale_feature_dist <- function(mat) as.matrix(stats::dist(.standardize_feature_mat(mat)))

.agg_by_catalog <- function(df, cols, cats) {
  out <- matrix(NA_real_, nrow = length(cats), ncol = length(cols))
  if (length(cols) == 0L || is.null(df) || nrow(df) == 0L || !("catalogNumber" %in% names(df))) return(out)
  dcats <- trimws(as.character(df$catalogNumber))
  for (i in seq_along(cats)) {
    if (is.na(cats[i]) || !nzchar(cats[i])) next
    hits <- which(dcats == cats[i])
    if (length(hits) > 0L) out[i, ] <- apply(as.matrix(df[hits, cols, drop = FALSE]), 2L, function(x) stats::median(as.numeric(x), na.rm = TRUE))
  }
  out
}

.build_landscape_summary_df <- function(
  n_geo, med_n, guard, excl, r2 = NA_real_, p_all = NA_real_, b_ibd = NA_real_, p_ibd = NA_real_,
  b_ibe = NA_real_, p_ibe = NA_real_, b_m = NA_real_, p_m = NA_real_, r2_sp = NA_real_,
  r2_nonsp = NA_real_, mig_w = NA_real_, mig_lam = NA_real_, msr_p_rda = NA_real_, mlpe_rho = NA_real_
) {
  data.frame(
    n_georef_samples = n_geo, median_n_per_pop = med_n, small_n_guardrail_active = guard, excluded_large_n_methods = excl,
    mmrr_r2 = round(r2, 4), mmrr_p_overall = round(p_all, 4), mmrr_beta_ibd = round(b_ibd, 4), mmrr_p_ibd = round(p_ibd, 4),
    mmrr_beta_ibe = round(b_ibe, 4), mmrr_p_ibe = round(p_ibe, 4), mmrr_beta_morph = round(b_m, 4), mmrr_p_morph = round(p_m, 4),
    mlpe_rho = round(mlpe_rho, 4), dbmem_rda_r2_spatial = round(r2_sp, 4), dbmem_rda_r2_nonspatial = round(r2_nonsp, 4),
    dbmem_rda_msr_p_ibe = round(msr_p_rda, 4), laplacian_ibd_resid_mean_weight = round(mig_w, 4),
    laplacian_ibd_resid_cv_lambda = mig_lam, stringsAsFactors = FALSE
  )
}

.fetch_posthoc_step04_step05_covariates <- function(pass_df, db_path, run_id, demo) {
  n <- nrow(pass_df); pc_cands <- paste0("PC", 1:15)
  smooth_eco <- c("lithic_outcrop_index", "wetland_seepage_index", "hopkins_adjusted_doy_resid", "summer_moisture_deficit_idx", "maritime_continentality_idx", "fine_soil_ph", "climate_pc1", "climate_pc2")
  base_eco <- c("bio1_temp_mean", "bio12_precip_annual", "bio4_temp_seasonality", "soil_ph", "fine_soil_clay", "soil_clay", "elevation_m")
  eco_cands <- c(smooth_eco, base_eco)
  out_morph <- matrix(NA_real_, nrow = n, ncol = length(pc_cands), dimnames = list(NULL, pc_cands))
  out_eco <- matrix(NA_real_, nrow = n, ncol = length(eco_cands), dimnames = list(NULL, eco_cands))
  fill_mat <- function(dst, src, cols) {
    if (is.null(src) || length(cols) == 0L) return(dst)
    for (j in seq_along(cols)) { cn <- cols[j]; v <- suppressWarnings(as.numeric(src[, j])); ok <- !is.finite(dst[, cn]) & is.finite(v); if (any(ok)) dst[ok, cn] <- v[ok] }
    dst
  }
  for (cn in intersect(pc_cands, names(pass_df))) out_morph[, cn] <- suppressWarnings(as.numeric(pass_df[[cn]]))
  for (cn in intersect(eco_cands, names(pass_df))) out_eco[, cn] <- suppressWarnings(as.numeric(pass_df[[cn]]))
  cats <- if ("catalogNumber" %in% names(pass_df)) trimws(as.character(pass_df$catalogNumber)) else rep("", n)
  lat_p <- if ("decimalLatitude" %in% names(pass_df)) suppressWarnings(as.numeric(pass_df$decimalLatitude)) else rep(NA_real_, n)
  lon_p <- if ("decimalLongitude" %in% names(pass_df)) suppressWarnings(as.numeric(pass_df$decimalLongitude)) else rep(NA_real_, n)
  k5 <- ifelse(is.finite(lat_p) & is.finite(lon_p), sprintf("%.5f_%.5f", lat_p, lon_p), NA_character_)
  k4 <- ifelse(is.finite(lat_p) & is.finite(lon_p), sprintf("%.4f_%.4f", round(lat_p, 4), round(lon_p, 4)), NA_character_)
  fill_by_key <- function(dst, tbl_df, cols) {
    if (is.null(tbl_df) || nrow(tbl_df) == 0L || !("lat_lon_key" %in% names(tbl_df)) || length(cols) == 0L) return(dst)
    tk <- as.character(tbl_df$lat_lon_key); idx <- match(k5, tk); mk <- is.na(idx) & !is.na(k4); if (any(mk)) idx[mk] <- match(k4[mk], tk)
    ok_r <- which(!is.na(idx))
    if (length(ok_r) > 0L) for (cn in cols) {
      v <- suppressWarnings(as.numeric(tbl_df[[cn]][idx[ok_r]])); fi <- ok_r[!is.finite(dst[ok_r, cn]) & is.finite(v)]
      if (length(fi) > 0L) dst[fi, cn] <- suppressWarnings(as.numeric(tbl_df[[cn]][idx[fi]]))
    }
    dst
  }
  if (!isTRUE(demo) && !is.null(db_path) && nzchar(db_path) && file.exists(db_path) && requireNamespace("DBI", quietly = TRUE) && requireNamespace("RSQLite", quietly = TRUE)) {
    conn <- if (exists("connect_packera_db", mode = "function")) tryCatch(connect_packera_db(db_path = db_path, read_only = TRUE, demo = FALSE), error = function(e) NULL) else NULL
    if (!is.null(conn)) {
      on.exit(tryCatch(DBI::dbDisconnect(conn), error = function(e) NULL), add = TRUE)
      q_run <- function(tbl) tryCatch(if (nzchar(run_id)) DBI::dbGetQuery(conn, sprintf("SELECT * FROM %s WHERE run_id = ?", tbl), params = list(run_id)) else DBI::dbGetQuery(conn, sprintf("SELECT * FROM %s", tbl)), error = function(e) NULL)
      mv <- if (nzchar(run_id) && exists("fetch_run_master_view", mode = "function")) tryCatch(fetch_run_master_view(conn, run_id = run_id), error = function(e) NULL) else if (DBI::dbExistsTable(conn, "v_integrative_triage_master")) q_run("v_integrative_triage_master") else NULL
      if (!is.null(mv) && nrow(mv) > 0L) {
        mc <- intersect(pc_cands, names(mv)); ec <- intersect(eco_cands, names(mv))
        if (length(mc) > 0L) out_morph <- fill_mat(out_morph, .agg_by_catalog(mv, mc, cats), mc)
        if (length(ec) > 0L) out_eco <- fill_mat(out_eco, .agg_by_catalog(mv, ec, cats), ec)
      }
      if (DBI::dbExistsTable(conn, "spatial_rf_predictions")) {
        srf_df <- q_run("spatial_rf_predictions")
        if (!is.null(srf_df) && nrow(srf_df) > 0L) { ec_s <- intersect(eco_cands, names(srf_df)); if (length(ec_s) > 0L) { out_eco <- fill_mat(out_eco, .agg_by_catalog(srf_df, ec_s, cats), ec_s); out_eco <- fill_by_key(out_eco, srf_df, ec_s) } }
      }
      if (DBI::dbExistsTable(conn, "otu_morphometrics")) {
        otu_df <- q_run("otu_morphometrics"); mc_o <- if (!is.null(otu_df) && nrow(otu_df) > 0L) intersect(pc_cands, names(otu_df)) else character(0)
        if (length(mc_o) > 0L) out_morph <- fill_mat(out_morph, .agg_by_catalog(otu_df, mc_o, cats), mc_o)
      }
      uk_ec <- unique(c(k5[!is.na(k5)], k4[!is.na(k4)]))
      if (length(uk_ec) > 0L && DBI::dbExistsTable(conn, "environmental_cache")) {
        qk_ec <- paste(vapply(uk_ec, function(s) as.character(DBI::dbQuoteString(conn, s)), character(1)), collapse = ", ")
        ec_df <- tryCatch(DBI::dbGetQuery(conn, sprintf("SELECT * FROM environmental_cache WHERE lat_lon_key IN (%s)", qk_ec)), error = function(e) NULL)
        if (!is.null(ec_df) && nrow(ec_df) > 0L) out_eco <- fill_by_key(out_eco, ec_df, intersect(eco_cands, names(ec_df)))
      }
    }
  }
  valid_col <- function(v) { fv <- v[is.finite(v)]; length(fv) >= 4L && stats::sd(fv) > 1e-9 }
  ok_sm <- smooth_eco[vapply(smooth_eco, function(cn) valid_col(out_eco[, cn]), logical(1))]
  keep_eco <- if (length(ok_sm) > 0L) ok_sm else base_eco[vapply(base_eco, function(cn) valid_col(out_eco[, cn]), logical(1))]
  ok_m <- pc_cands[vapply(pc_cands, function(cn) valid_col(out_morph[, cn]), logical(1))]
  list(morph = if (length(ok_m) > 0L) out_morph[, ok_m, drop = FALSE] else matrix(NA_real_, nrow = n, ncol = 0L),
       eco = if (length(keep_eco) > 0L) out_eco[, keep_eco, drop = FALSE] else matrix(numeric(0), nrow = n, ncol = 0L))
}

.fit_mmrr_model_table <- function(
  dg_sub, d_geo_log, d_eco, d_morph, use_morph, eff_perm, use_eco = TRUE,
  eco_std = NULL, msr_basis = NULL, d_sp = NULL, use_sp_cond = FALSE, seed = 202611L
) {
  ut <- upper.tri(dg_sub); n_pairs <- sum(ut); m <- nrow(dg_sub); iu <- row(dg_sub)[ut]; ju <- col(dg_sub)[ut]
  y_v <- .zscore_vec(dg_sub[ut]); x1_v <- .zscore_vec(d_geo_log[ut])
  x2_v <- if (isTRUE(use_eco)) .zscore_vec(d_eco[ut]) else numeric(0)
  x3_v <- if (use_morph) .zscore_vec(d_morph[ut]) else numeric(0)
  base_X <- if (isTRUE(use_sp_cond) && !is.null(d_sp)) cbind(Intercept = 1.0, SpeciesDiff = .zscore_vec(d_sp[ut])) else matrix(1.0, nrow = n_pairs, ncol = 1L, dimnames = list(NULL, "Intercept"))
  specs <- list(Null = base_X, IBD_only = cbind(base_X, IBD = x1_v))
  if (isTRUE(use_eco)) {
    specs[["IBE_only"]] <- cbind(base_X, IBE = x2_v)
    specs[["IBD_plus_IBE"]] <- cbind(base_X, IBD = x1_v, IBE = x2_v)
    if (use_morph) specs[["IBD_plus_IBE_plus_Morph"]] <- cbind(base_X, IBD = x1_v, IBE = x2_v, Morph = x3_v)
  } else if (use_morph) specs[["IBD_plus_Morph"]] <- cbind(base_X, IBD = x1_v, Morph = x3_v)

  m_names <- names(specs); fits <- lapply(specs, function(X) fit_mlpe_gls_r(X, y_v, iu, ju, m))
  k_vec <- vapply(fits, function(f) as.integer(f$k_mlpe), integer(1L))
  rho_vec <- vapply(fits, function(f) as.numeric(f$rho), numeric(1L))
  r2_vec <- vapply(fits, function(f) as.numeric(f$r2_marginal), numeric(1L))
  adj_r2_vec <- vapply(seq_along(m_names), function(i) if (ncol(specs[[i]]) <= ncol(base_X)) 0.0 else max(0.0, 1.0 - (1.0 - r2_vec[i]) * (m - 1.0) / max(1.0, m - ncol(specs[[i]]))), numeric(1L))
  aicc_vec <- vapply(fits, function(f) as.numeric(f$aicc_node), numeric(1L))
  delta_aicc <- aicc_vec - min(aicc_vec); w_aicc <- exp(-0.5 * delta_aicc); w_aicc <- w_aicc / sum(w_aicc)
  full_idx <- length(m_names); full_name <- m_names[full_idx]; fb <- fits[[full_name]]$beta
  b_ibd <- if ("IBD" %in% names(fb)) unname(fb["IBD"]) else NA_real_
  b_ibe <- if (isTRUE(use_eco) && "IBE" %in% names(fb)) unname(fb["IBE"]) else NA_real_
  b_morph <- if ("Morph" %in% names(fb)) unname(fb["Morph"]) else NA_real_

  idx_ibd <- match("IBD_only", m_names); idx_ii <- match("IBD_plus_IBE", m_names)
  r2_ibd_at_ii <- if (isTRUE(use_eco)) fit_mlpe_gls_r(specs[[idx_ibd]], y_v, iu, ju, m, fixed_rho = rho_vec[idx_ii])$r2_marginal else r2_vec[idx_ibd]
  delta_r2_obs <- if (isTRUE(use_eco)) max(0.0, r2_vec[idx_ii] - r2_ibd_at_ii) else NA_real_
  dg_perm_src <- dg_sub
  if (isTRUE(use_sp_cond) && !is.null(d_sp)) {
    r_sp <- stats::lm.fit(base_X, y_v)$residuals
    dg_perm_src <- matrix(0.0, nrow = m, ncol = m); dg_perm_src[ut] <- r_sp; dg_perm_src <- dg_perm_src + t(dg_perm_src)
  }
  perms_mm <- replicate(eff_perm, sample.int(m), simplify = FALSE)
  use_msr_eco <- isTRUE(use_eco) && !is.null(eco_std) && !is.null(msr_basis)
  msr_dr <- if (use_msr_eco) precompute_msr_draws_r(msr_basis, eff_perm, seed = as.integer(seed) + 17L) else NULL
  eval_mm_chunk <- function(idx_v) {
    gm <- integer(length(m_names)); gibd <- 0L; gibe <- 0L; gmp <- 0L; gpi <- 0L
    for (pm in idx_v) {
      perm <- perms_mm[[pm]]; yp <- .zscore_vec(dg_perm_src[perm, perm][ut])
      for (j in seq_along(m_names)[-1L]) {
        fp <- fit_mlpe_gls_r(specs[[j]], yp, iu, ju, m, fixed_rho = rho_vec[j])
        if (fp$r2_marginal >= r2_vec[j] - 1e-12) gm[j] <- gm[j] + 1L
        if (j == full_idx) {
          bp <- fp$beta
          if (is.finite(b_ibd) && "IBD" %in% names(bp) && is.finite(bp["IBD"]) && abs(bp["IBD"]) >= abs(b_ibd)) gibd <- gibd + 1L
          if ("Morph" %in% names(bp) && is.finite(b_morph) && is.finite(bp["Morph"]) && abs(bp["Morph"]) >= abs(b_morph)) gmp <- gmp + 1L
        }
      }
      if (isTRUE(use_eco)) {
        x2_p <- if (use_msr_eco) .zscore_vec(as.matrix(stats::dist(apply_msr_draw_r(eco_std, msr_basis, msr_dr, pm)))[ut]) else .zscore_vec(d_eco[perm, perm][ut])
        X_fp <- specs[[full_idx]]; X_fp[, "IBE"] <- x2_p
        f_eb <- fit_mlpe_gls_r(X_fp, y_v, iu, ju, m, fixed_rho = rho_vec[full_idx])
        if (is.finite(b_ibe) && is.finite(f_eb$beta["IBE"]) && abs(f_eb$beta["IBE"]) >= abs(b_ibe)) gibe <- gibe + 1L
        X_ip <- specs[[idx_ii]]; X_ip[, "IBE"] <- x2_p
        f_ii <- fit_mlpe_gls_r(X_ip, y_v, iu, ju, m, fixed_rho = rho_vec[idx_ii])
        if (max(0.0, f_ii$r2_marginal - r2_ibd_at_ii) >= delta_r2_obs - 1e-12) gpi <- gpi + 1L
      }
    }
    c(gm, gibd, gibe, gmp, gpi)
  }
  nw_mm <- if (eff_perm >= 99L && exists("plantmatics_par_lapply", mode = "function") && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(64L, ceiling(eff_perm / 16L)) else 1L
  mm_tot <- if (nw_mm > 1L) Reduce("+", plantmatics_par_lapply(parallel::splitIndices(eff_perm, nw_mm), eval_mm_chunk, mc.cores = nw_mm)) else eval_mm_chunk(seq_len(eff_perm))
  nk <- length(m_names); ge_mod <- mm_tot[seq_len(nk)]; ge_ibd <- mm_tot[nk + 1L]; ge_ibe <- mm_tot[nk + 2L]; ge_morph <- mm_tot[nk + 3L]; ge_part_ibe <- mm_tot[nk + 4L]
  perm_p <- vapply(seq_along(m_names), function(j) if (j == 1L) 1.0 else (ge_mod[j] + 1.0) / (eff_perm + 1.0), numeric(1L))
  p_part_ibe <- if (isTRUE(use_eco)) (ge_part_ibe + 1.0) / (eff_perm + 1.0) else NA_real_
  models_df <- data.frame(
    model_name = m_names, n_samples = rep(as.integer(m), nk), n_pairs = rep(as.integer(n_pairs), nk),
    k_params = k_vec, mlpe_rho = round(rho_vec, 4), r2 = round(r2_vec, 4), adj_r2 = round(adj_r2_vec, 4),
    aicc = round(aicc_vec, 4), delta_aicc = round(delta_aicc, 4), akaike_weight = round(w_aicc, 4),
    delta_r2_ibe_given_ibd = if (isTRUE(use_eco)) ifelse(m_names == "IBD_plus_IBE", round(delta_r2_obs, 4), NA_real_) else rep(NA_real_, nk),
    perm_p_value = round(perm_p, 4),
    partial_ibe_p_value = if (isTRUE(use_eco)) ifelse(m_names == "IBD_plus_IBE", round(p_part_ibe, 4), NA_real_) else rep(NA_real_, nk),
    is_selected_model = seq_len(nk) == which.min(aicc_vec), stringsAsFactors = FALSE
  )
  list(
    models_df = models_df, r2_full = r2_vec[full_idx], p_full = perm_p[full_idx], mlpe_rho = rho_vec[full_idx],
    b_ibd = b_ibd, p_ibd = if (is.finite(b_ibd)) (ge_ibd + 1.0) / (eff_perm + 1.0) else NA_real_,
    b_ibe = if (isTRUE(use_eco)) b_ibe else NA_real_, p_ibe = if (isTRUE(use_eco) && is.finite(b_ibe)) (ge_ibe + 1.0) / (eff_perm + 1.0) else NA_real_,
    b_morph = b_morph, p_morph = if (is.finite(b_morph)) (ge_morph + 1.0) / (eff_perm + 1.0) else NA_real_
  )
}

.select_laplacian_ibd_resid_edges <- function(pass_df, geo_idx, lat, lon, dg_sub, d_geo, d_geo_log, d_sp = NULL, use_sp_cond = FALSE) {
  m <- length(geo_idx); ut <- upper.tri(dg_sub); k_nn <- min(3L, m - 1L); A_sp <- matrix(0.0, nrow = m, ncol = m)
  add_edge <- function(u, v) { w <- 1.0 / (1.0 + d_geo_log[u, v]); A_sp[u, v] <<- w; A_sp[v, u] <<- w }
  for (a in seq_len(m)) for (b in setdiff(order(d_geo[a, ]), a)[seq_len(k_nn)]) add_edge(a, b)
  in_tree <- rep(FALSE, m); in_tree[1L] <- TRUE
  for (step_mst in seq_len(m - 1L)) {
    pos <- which.min(d_geo[in_tree, !in_tree, drop = FALSE])
    u_idx <- which(in_tree)[((pos - 1L) %% sum(in_tree)) + 1L]; v_idx <- which(!in_tree)[((pos - 1L) %/% sum(in_tree)) + 1L]
    add_edge(u_idx, v_idx); in_tree[v_idx] <- TRUE
  }
  L_sp <- diag(rowSums(A_sp)) - A_sp; lambdas <- c(1e-3, 1e-2, 1e-1, 1.0, 10.0); nl <- length(lambdas); I_m1 <- diag(m - 1L)
  eval_mig_v <- function(v) {
    tr <- setdiff(seq_len(m), v); dgl_t <- d_geo_log[tr, tr, drop = FALSE]; ut_tr <- upper.tri(dgl_t)
    X_tr <- if (isTRUE(use_sp_cond) && !is.null(d_sp)) cbind(1.0, dgl_t[ut_tr], d_sp[tr, tr, drop = FALSE][ut_tr]) else cbind(1.0, dgl_t[ut_tr])
    fit_tr <- stats::lm.fit(X_tr, dg_sub[tr, tr, drop = FALSE][ut_tr]); b_tr <- ifelse(is.na(fit_tr$coefficients), 0.0, fit_tr$coefficients)
    res_tr <- matrix(0.0, nrow = m - 1L, ncol = m - 1L); res_tr[ut_tr] <- fit_tr$residuals; res_tr <- res_tr + t(res_tr)
    u_tr <- rowSums(res_tr) / max(1.0, m - 2.0); A_tr <- A_sp[tr, tr, drop = FALSE]; L_tr <- diag(rowSums(A_tr)) - A_tr
    w_v <- A_sp[v, tr]; w_v <- if (sum(w_v) > 0.0) w_v / sum(w_v) else rep(1.0 / (m - 1L), m - 1L)
    pred_v <- b_tr[1L] + b_tr[2L] * d_geo_log[v, tr] + (if (isTRUE(use_sp_cond) && !is.null(d_sp) && length(b_tr) >= 3L) b_tr[3L] * d_sp[v, tr] else 0.0)
    base_d <- dg_sub[v, tr] - pred_v; ss <- numeric(nl); nn <- numeric(nl)
    for (li in seq_len(nl)) {
      u_sm <- tryCatch(as.numeric(solve(I_m1 + lambdas[li] * L_tr, u_tr)), error = function(e) u_tr)
      ev <- (base_d - (sum(w_v * u_sm) + u_sm))^2; ok <- is.finite(ev); ss[li] <- sum(ev[ok]); nn[li] <- sum(ok)
    }
    c(ss, nn)
  }
  nw_f <- if (m >= 16L && exists("plantmatics_par_lapply", mode = "function") && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(64L, m) else 1L
  fv_tot <- Reduce("+", if (nw_f > 1L) plantmatics_par_lapply(seq_len(m), eval_mig_v, mc.cores = nw_f) else lapply(seq_len(m), eval_mig_v))
  cv_lambda <- lambdas[which.min(fv_tot[seq_len(nl)] / pmax(1.0, fv_tot[(nl + 1L):(2L * nl)]))]
  X_ibd <- if (isTRUE(use_sp_cond) && !is.null(d_sp)) cbind(1.0, d_geo_log[ut], d_sp[ut]) else cbind(1.0, d_geo_log[ut])
  fit_ibd <- stats::lm.fit(X_ibd, dg_sub[ut])
  resid_mat <- matrix(0.0, nrow = m, ncol = m); resid_mat[ut] <- fit_ibd$residuals; resid_mat <- resid_mat + t(resid_mat)
  S_sp <- tryCatch(solve(diag(m) + cv_lambda * L_sp), error = function(e) diag(m))
  resid_smooth <- S_sp %*% resid_mat %*% t(S_sp); denom <- max(0.02, stats::sd(resid_smooth[ut], na.rm = TRUE))
  idx_e <- which(A_sp > 0.0 & upper.tri(A_sp), arr.ind = TRUE); ia <- idx_e[, 1L]; ib <- idx_e[, 2L]
  edges_df <- data.frame(
    sample_a = pass_df$genetic_sample_id[geo_idx[ia]], sample_b = pass_df$genetic_sample_id[geo_idx[ib]],
    lon_a = lon[geo_idx[ia]], lat_a = lat[geo_idx[ia]], lon_b = lon[geo_idx[ib]], lat_b = lat[geo_idx[ib]],
    geo_km = round(d_geo[idx_e], 2), d_geno = round(dg_sub[idx_e], 4),
    laplacian_ibd_resid_migration = round(pmax(-2.5, pmin(2.5, -resid_smooth[idx_e] / denom)), 4), stringsAsFactors = FALSE
  )
  list(edges_df = edges_df, cv_lambda = cv_lambda)
}

run_step06_landscape_genomics <- function(pass_df, d_geno_mat, db_path = "", run_id = "", demo = FALSE, seed = 202611L, n_perm = 999L, out_dir = "") {
  old_seed <- if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) get(".Random.seed", envir = .GlobalEnv, inherits = FALSE) else NULL
  on.exit({ if (is.null(old_seed)) { if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv) } else assign(".Random.seed", old_seed, envir = .GlobalEnv) }, add = TRUE)
  set.seed(as.integer(seed))
  if (!exists("collapse_bio_replicates_step06", mode = "function") && file.exists("plantmatics/genomics/phylo/step06_ld_and_triangulaR_utils.R")) source("plantmatics/genomics/phylo/step06_ld_and_triangulaR_utils.R")
  if (exists("collapse_bio_replicates_step06", mode = "function")) {
    col_res <- collapse_bio_replicates_step06(pass_df, d_mat = d_geno_mat)
    if (col_res$n_collapsed > 0L) { pass_df <- col_res$pass_df; d_geno_mat <- col_res$d_mat }
  }
  pop_tab <- table(as.character(pass_df$population_id[!is.na(pass_df$population_id) & nzchar(pass_df$population_id)]))
  median_n_pop <- if (length(pop_tab) > 0L) stats::median(as.numeric(pop_tab)) else 1.0
  small_n_guard <- isTRUE(median_n_pop < 5.0)
  excl_str <- if (small_n_guard) "WeirCockerham_FST_OutFLANK_BayeScan;SFS_dadi_fsc2_TajimaD;1D_cline_HZAR" else "none"
  if (small_n_guard) message(sprintf("[Step 06 Landscape] small_n_guardrail_active=TRUE (median n/pop=%.1f < 5): disabling Fst outliers (OutFLANK/BayeScan), SFS demography (dadi/fsc2), and HZAR clines.", median_n_pop))

  lat <- suppressWarnings(as.numeric(pass_df$decimalLatitude)); lon <- suppressWarnings(as.numeric(pass_df$decimalLongitude))
  geo_idx <- .filter_step06_valid_geo_idx(pass_df, lat, lon, db_path = db_path)
  if (length(geo_idx) < 4L) {
    empty_mmrr <- data.frame(
      model_name = character(0), n_samples = integer(0), n_pairs = integer(0), k_params = integer(0), mlpe_rho = numeric(0),
      r2 = numeric(0), adj_r2 = numeric(0), aicc = numeric(0), delta_aicc = numeric(0), akaike_weight = numeric(0),
      delta_r2_ibe_given_ibd = numeric(0), perm_p_value = numeric(0), partial_ibe_p_value = numeric(0), is_selected_model = logical(0), stringsAsFactors = FALSE
    )
    if (nzchar(out_dir)) { dir.create(out_dir, recursive = TRUE, showWarnings = FALSE); utils::write.csv(empty_mmrr, file.path(out_dir, "mmrr_model_selection.csv"), row.names = FALSE) }
    return(list(summary_df = .build_landscape_summary_df(length(geo_idx), median_n_pop, small_n_guard, excl_str), feems_edges_df = data.frame(), mmrr_models_df = empty_mmrr))
  }

  d_geo <- .haversine_km_mat(lat[geo_idx], lon[geo_idx]); d_geo_log <- log(pmax(d_geo, 1.0)); diag(d_geo_log) <- 0.0
  dg_sub <- d_geno_mat[geo_idx, geo_idx, drop = FALSE]; ut <- upper.tri(dg_sub)
  sp_geo <- if ("species_standardized" %in% names(pass_df)) trimws(as.character(pass_df$species_standardized[geo_idx])) else rep("", length(geo_idx))
  sp_geo[is.na(sp_geo)] <- ""
  d_sp <- outer(sp_geo, sp_geo, FUN = function(a, b) as.numeric(a != b)); diag(d_sp) <- 0.0
  use_sp_cond <- length(unique(sp_geo[nzchar(sp_geo)])) >= 2L && isTRUE(stats::sd(d_sp[ut], na.rm = TRUE) > 1e-8)

  covs <- .fetch_posthoc_step04_step05_covariates(pass_df[geo_idx, , drop = FALSE], db_path, run_id, demo)
  eco_mat <- covs$eco; has_eco_rows <- ncol(eco_mat) > 0L && sum(rowSums(is.finite(eco_mat)) > 0L) >= 4L
  eco_std <- if (has_eco_rows) .standardize_feature_mat(eco_mat) else NULL
  d_eco <- if (!is.null(eco_std)) as.matrix(stats::dist(eco_std)) else matrix(0.0, nrow = length(geo_idx), ncol = length(geo_idx))
  sd_eco <- if (has_eco_rows) stats::sd(d_eco[ut], na.rm = TRUE) else 0.0
  cor_ge <- if (has_eco_rows && is.finite(sd_eco) && sd_eco > 1e-8) suppressWarnings(stats::cor(d_geo_log[ut], d_eco[ut], use = "complete.obs")) else NA_real_
  use_eco <- has_eco_rows && is.finite(sd_eco) && sd_eco > 1e-8 && (!is.finite(cor_ge) || abs(cor_ge) < 0.95)
  morph_mat <- covs$morph; has_morph <- ncol(morph_mat) > 0L && sum(rowSums(is.finite(morph_mat)) > 0L) >= 4L
  d_morph <- if (has_morph) .scale_feature_dist(morph_mat) else matrix(0.0, nrow = length(geo_idx), ncol = length(geo_idx))
  use_morph <- has_morph && stats::sd(d_morph[ut], na.rm = TRUE) > 1e-8

  eff_perm <- min(max(1L, as.integer(n_perm)), 9999L); if (nrow(dg_sub) <= 6L) eff_perm <- min(eff_perm, 719L)
  msr_basis <- build_msr_spatial_basis_r(d_geo)
  mmrr_res <- .fit_mmrr_model_table(dg_sub, d_geo_log, d_eco, d_morph, use_morph, eff_perm, use_eco = use_eco, eco_std = eco_std, msr_basis = msr_basis, d_sp = d_sp, use_sp_cond = use_sp_cond, seed = seed)
  if (nzchar(out_dir)) { dir.create(out_dir, recursive = TRUE, showWarnings = FALSE); utils::write.csv(mmrr_res$models_df, file.path(out_dir, "mmrr_model_selection.csv"), row.names = FALSE) }

  prda_res <- compute_msr_partial_rda_r(if (use_eco) eco_mat else NULL, lat[geo_idx], lon[geo_idx], dg_sub, species_vec = sp_geo, n_perm = min(eff_perm, 499L), seed = seed)
  mig_res <- .select_laplacian_ibd_resid_edges(pass_df, geo_idx, lat, lon, dg_sub, d_geo, d_geo_log, d_sp = d_sp, use_sp_cond = use_sp_cond)
  summary_df <- .build_landscape_summary_df(
    length(geo_idx), median_n_pop, small_n_guard, excl_str, mmrr_res$r2_full, mmrr_res$p_full,
    mmrr_res$b_ibd, mmrr_res$p_ibd, mmrr_res$b_ibe, mmrr_res$p_ibe, mmrr_res$b_morph, mmrr_res$p_morph,
    prda_res$r2_spatial, prda_res$r2_nonspatial, mean(mig_res$edges_df$laplacian_ibd_resid_migration, na.rm = TRUE),
    mig_res$cv_lambda, prda_res$msr_p_ibe, mmrr_res$mlpe_rho
  )
  list(summary_df = summary_df, feems_edges_df = mig_res$edges_df, mmrr_models_df = mmrr_res$models_df)
}
