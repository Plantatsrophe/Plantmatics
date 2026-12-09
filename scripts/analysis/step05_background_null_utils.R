#!/usr/bin/env Rscript
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: scripts/analysis/step05_background_null_utils.R
# Step 05 shared utilities: contiguous spatial k-means blocks, Ray-Lindsay/Hennig
# ridgeline ratio, accessible-M spatial clustering nulls, derived M predictors,
# exact Cliff-Ord Moran's I, OOF Platt calibration, and blind SGMC corroboration.
# ==============================================================================

.s05_rng_exec <- function(seed, expr) {
  if (exists("with_preserved_rng_seed_r", mode = "function")) return(with_preserved_rng_seed_r(as.integer(seed), expr))
  had_s <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  old_s <- if (had_s) get(".Random.seed", envir = .GlobalEnv, inherits = FALSE) else NULL
  on.exit({ if (had_s) assign(".Random.seed", old_s, envir = .GlobalEnv) else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv) }, add = TRUE)
  set.seed(as.integer(seed)); force(expr)
}

.s05_project_xy_km <- function(coords) {
  lon <- suppressWarnings(as.numeric(coords[, 1L])); lat <- suppressWarnings(as.numeric(coords[, 2L]))
  lat0 <- stats::median(lat[is.finite(lat)], na.rm = TRUE); if (!is.finite(lat0)) lat0 <- 35.0
  cbind(x_km = lon * 111.32 * max(0.20, cos(lat0 * pi / 180.0)), y_km = lat * 111.32)
}

.s05_kmeans_ordered <- function(xy_mat, k_target, seed = 42L) {
  n_u <- nrow(xy_mat); u_xy <- unique(round(xy_mat, 6)); k_eff <- max(1L, min(as.integer(k_target), nrow(u_xy)))
  if (k_eff <= 1L) return(rep(1L, n_u))
  km <- .s05_rng_exec(seed, tryCatch(stats::kmeans(xy_mat, centers = k_eff, iter.max = 50L, nstart = 10L), error = function(e) NULL))
  if (is.null(km)) { ox <- order(xy_mat[, 1L], xy_mat[, 2L]); cl <- integer(n_u); cl[ox] <- as.integer(cut(seq_len(n_u), breaks = k_eff, labels = FALSE)); return(cl) }
  match(as.integer(km$cluster), order(round(km$centers[, 1L], 4), round(km$centers[, 2L], 4)))
}

assign_contiguous_spatial_kmeans_blocks <- function(coords, k = 5L, group_vec = NULL, deme_tol_km = 1.0, seed = 42L) {
  coords <- as.matrix(coords); n <- nrow(coords); if (n == 0L) return(integer(0))
  k_req <- max(2L, as.integer(k)); xy <- .s05_project_xy_km(coords); ok <- is.finite(xy[, 1L]) & is.finite(xy[, 2L])
  if (!any(ok)) { out <- rep(1L, n); attr(out, "narrow_endemics") <- character(0); return(out) }
  for (j in 1:2) if (any(!ok)) xy[!ok, j] <- stats::median(xy[ok, j], na.rm = TRUE)
  tol <- max(0.25, as.numeric(deme_tol_km)); d_key <- paste0(floor(xy[, 1L] / tol), "_", floor(xy[, 2L] / tol))
  u_demes <- unique(d_key); d_idx <- match(d_key, u_demes)
  deme_xy <- cbind(as.numeric(tapply(xy[, 1L], d_idx, mean)), as.numeric(tapply(xy[, 2L], d_idx, mean)))
  if (nrow(deme_xy) < 2L) { out <- rep(1L, n); attr(out, "narrow_endemics") <- character(0); return(out) }
  folds <- as.integer(.s05_kmeans_ordered(deme_xy, min(k_req, nrow(deme_xy)), seed = seed)[d_idx])
  narrow_end <- character(0)
  if (!is.null(group_vec) && length(group_vec) == n) {
    g_chr <- as.character(group_vec); g_tab <- table(g_chr[!is.na(g_chr)]); m_grps <- names(g_tab[g_tab >= 2L]); u_macro <- sort(unique(folds))
    for (gi in seq_along(m_grps)) {
      g_nm <- m_grps[gi]; idx_g <- which(!is.na(g_chr) & g_chr == g_nm); if (length(unique(folds[idx_g])) >= 2L) next
      g_demes <- unique(d_idx[idx_g]); if (length(g_demes) < 2L) next
      narrow_end <- c(narrow_end, g_nm)
      sub_f <- .s05_kmeans_ordered(deme_xy[g_demes, , drop = FALSE], min(length(u_macro), k_req, length(g_demes)), seed = as.integer(seed) + gi * 17L)
      folds[idx_g] <- as.integer(u_macro[sub_f[match(d_idx[idx_g], g_demes)]])
    }
  }
  attr(folds, "narrow_endemics") <- unique(narrow_end); folds
}

compute_gaussian_ridgeline_ratio <- function(pi1, mu1, Sig1, pi2, mu2, Sig2, n_grid = 81L) {
  d <- length(mu1); if (d < 1L || !is.finite(pi1) || !is.finite(pi2) || pi1 <= 0.0 || pi2 <= 0.0) return(1.0)
  w1 <- pi1 / (pi1 + pi2); w2 <- pi2 / (pi1 + pi2)
  reg_s <- function(S) { S <- as.matrix(S); S[!is.finite(S)] <- 0.0; S <- 0.5 * (S + t(S)); S + diag(max(1e-6, 1e-4 * mean(pmax(diag(S), 1e-6))), d, d) }
  S1 <- reg_s(Sig1); S2 <- reg_s(Sig2); inv1 <- tryCatch(solve(S1), error = function(e) NULL); inv2 <- tryCatch(solve(S2), error = function(e) NULL)
  if (is.null(inv1) || is.null(inv2)) return(1.0)
  ld1 <- as.numeric(determinant(S1, logarithm = TRUE)$modulus); ld2 <- as.numeric(determinant(S2, logarithm = TRUE)$modulus)
  if (!is.finite(ld1) || !is.finite(ld2)) return(1.0)
  c1 <- log(w1) - 0.5 * (d * log(2.0 * pi) + ld1); c2 <- log(w2) - 0.5 * (d * log(2.0 * pi) + ld2)
  v1 <- as.numeric(inv1 %*% mu1); v2 <- as.numeric(inv2 %*% mu2)
  ldens <- vapply(seq(0.0, 1.0, length.out = max(21L, as.integer(n_grid))), function(a) {
    xa <- tryCatch(as.numeric(solve((1.0 - a) * inv1 + a * inv2, (1.0 - a) * v1 + a * v2)), error = function(e) (1.0 - a) * mu1 + a * mu2)
    d1 <- xa - mu1; d2 <- xa - mu2
    l1 <- c1 - 0.5 * as.numeric(t(d1) %*% inv1 %*% d1); l2 <- c2 - 0.5 * as.numeric(t(d2) %*% inv2 %*% d2)
    mx <- max(l1, l2); mx + log(exp(l1 - mx) + exp(l2 - mx))
  }, numeric(1))
  if (any(!is.finite(ldens))) return(1.0)
  df_d <- diff(ldens); pks <- which(c(TRUE, df_d > 0.0) & c(df_d < 0.0, TRUE)); if (length(pks) < 2L) return(1.0)
  p_ord <- pks[order(ldens[pks], decreasing = TRUE)][1:2]; i_lo <- min(p_ord); i_hi <- max(p_ord)
  if ((i_hi - i_lo) <= 1L) return(1.0)
  as.numeric(min(1.0, max(0.0, exp(min(ldens[i_lo:i_hi]) - min(ldens[i_lo], ldens[i_hi])))))
}

extract_derived_background_m_predictors <- function(bg_coords, pred_cols, env_dir = "data/environmental") {
  n_b <- nrow(bg_coords)
  if (n_b == 0L || length(pred_cols) == 0L || is.null(env_dir) || !nzchar(env_dir) || !dir.exists(env_dir)) {
    return(list(X_bg_df = NULL, sgmc_lithology_class = rep(NA_character_, n_b), avail_cols = character(0)))
  }
  req_cols <- unique(c(
    pred_cols,
    if ("log_elevation_m" %in% pred_cols) c("elevation_m") else character(0),
    if ("summer_moisture_deficit_idx" %in% pred_cols) c("bio10_mean_temp_warmest_qtr", "bio14_precip_driest_month", "bio17_precip_driest_qtr") else character(0),
    if ("maritime_continentality_idx" %in% pred_cols) c("bio4_temp_seasonality", "bio6_min_temp_coldest_month", "bio2_mean_diurnal_range") else character(0),
    if ("wetland_seepage_index" %in% pred_cols) c("topo_twi_30m") else character(0)
  ))
  base_df <- if (exists(".extract_real_raster_env_at_coords", mode = "function")) tryCatch(.extract_real_raster_env_at_coords(bg_coords, req_cols, env_dir = env_dir), error = function(e) NULL) else NULL
  out_df <- if (is.data.frame(base_df) && nrow(base_df) == n_b) base_df else { d0 <- as.data.frame(matrix(NA_real_, nrow = n_b, ncol = length(req_cols))); colnames(d0) <- req_cols; d0 }
  topo_req <- intersect(c("topo_tri_500m", "topo_elev_range_500m", "topo_twi_30m"), req_cols)
  mk_pt_df <- function() data.frame(longitude = as.numeric(bg_coords[, 1L]), latitude = as.numeric(bg_coords[, 2L]), decimalLongitude = as.numeric(bg_coords[, 1L]), decimalLatitude = as.numeric(bg_coords[, 2L]), stringsAsFactors = FALSE)
  if (length(topo_req) > 0L && dir.exists(file.path(env_dir, "dem_3dep_30m")) && exists("extract_micro_topography_3dep", mode = "function")) {
    tmp_t <- tryCatch(extract_micro_topography_3dep(mk_pt_df(), env_dir = env_dir, demo = FALSE), error = function(e) NULL)
    if (is.data.frame(tmp_t)) for (tc in intersect(topo_req, names(tmp_t))) if (any(is.finite(tmp_t[[tc]]))) out_df[[tc]] <- as.numeric(tmp_t[[tc]])
  }
  if ("summer_moisture_deficit_idx" %in% pred_cols && all(c("bio10_mean_temp_warmest_qtr", "bio14_precip_driest_month") %in% names(out_df))) {
    b10 <- as.numeric(out_df$bio10_mean_temp_warmest_qtr); b14 <- as.numeric(out_df$bio14_precip_driest_month)
    b17 <- if ("bio17_precip_driest_qtr" %in% names(out_df)) as.numeric(out_df$bio17_precip_driest_qtr) else rep(NA_real_, n_b)
    dry_p <- ifelse(is.finite(b17), b17 / 3.0, b14); ok <- is.finite(b10) & is.finite(dry_p)
    if (any(ok)) out_df$summer_moisture_deficit_idx[ok] <- round(pmax(4.0, 2.5 * pmax(0.0, b10[ok])) / pmax(dry_p[ok] + 10.0, 5.0), 4)
  }
  if ("maritime_continentality_idx" %in% pred_cols && all(c("bio4_temp_seasonality", "bio6_min_temp_coldest_month") %in% names(out_df))) {
    b4 <- as.numeric(out_df$bio4_temp_seasonality); b6 <- as.numeric(out_df$bio6_min_temp_coldest_month)
    b2 <- if ("bio2_mean_diurnal_range" %in% names(out_df)) as.numeric(out_df$bio2_mean_diurnal_range) else rep(NA_real_, n_b)
    ok <- is.finite(b4) & is.finite(b6)
    if (any(ok)) {
      b4_n <- ifelse(stats::median(abs(b4[ok]), na.rm = TRUE) > 50.0, b4 / 100.0, b4); dt <- ifelse(is.finite(b2), pmax(4.0, b2) / 12.0, 1.0)
      out_df$maritime_continentality_idx[ok] <- round((b6[ok] + 20.0) / pmax(b4_n[ok] * dt[ok], 1.0), 4)
    }
  }
  sgmc_vec <- rep(NA_character_, n_b)
  if (exists("extract_sgmc_lithology", mode = "function")) {
    tmp_s <- tryCatch(extract_sgmc_lithology(mk_pt_df(), env_dir = env_dir, demo = FALSE), error = function(e) NULL)
    if (is.data.frame(tmp_s) && "sgmc_lithology_class" %in% names(tmp_s)) sgmc_vec <- as.character(tmp_s$sgmc_lithology_class)
  }
  if ("wetland_seepage_index" %in% pred_cols && !any(is.finite(out_df$wetland_seepage_index)) && "topo_twi_30m" %in% names(out_df)) {
    tw <- as.numeric(out_df$topo_twi_30m); ok_t <- is.finite(tw)
    if (sum(ok_t) >= 5L && stats::sd(tw[ok_t]) > 1e-6) {
      rng <- range(tw[ok_t]); out_df$wetland_seepage_index[ok_t] <- round(pmin(1.0, pmax(0.0, 0.30 * (tw[ok_t] - rng[1L]) / max(rng[2L] - rng[1L], 1e-6))), 4)
    }
  }
  if ("log_elevation_m" %in% pred_cols && "elevation_m" %in% names(out_df)) {
    ev_b <- suppressWarnings(as.numeric(out_df$elevation_m))
    out_df$log_elevation_m <- ifelse(is.finite(ev_b), log1p(pmax(0.0, ev_b)), NA_real_)
  }
  keep_c <- intersect(pred_cols, names(out_df))
  avail <- keep_c[vapply(keep_c, function(cc) sum(is.finite(out_df[[cc]])) >= max(15L, as.integer(0.35 * n_b)), logical(1))]
  list(X_bg_df = out_df[, keep_c, drop = FALSE], sgmc_lithology_class = sgmc_vec, avail_cols = avail)
}

run_accessible_m_clustering_null <- function(ord_coords, coords_geo, g_sel, obs_delta_icl, env_dir = NULL, num_cols = character(0), B = 39L, seed = 42L, model_names = NULL, clamp_bounds = NULL) {
  ord_coords <- as.matrix(ord_coords); n <- nrow(ord_coords); d <- ncol(ord_coords); g_sel <- max(2L, as.integer(g_sel))
  if (n < 16L || d < 1L || !requireNamespace("mclust", quietly = TRUE)) {
    return(list(delta_icl_obs = obs_delta_icl, delta_icl_q95 = NA_real_, null_p = NA_real_, null_source = "Unavailable", passes = FALSE))
  }
  bm <- if (!is.null(env_dir) && nzchar(env_dir) && dir.exists(env_dir) && length(num_cols) >= 3L && exists("sample_barve_accessible_background_m", mode = "function")) {
    tryCatch(sample_barve_accessible_background_m(coords_geo, num_cols, env_dir = env_dir, n_bg = max(500L, 5L * n), seed = seed, demo = FALSE), error = function(e) NULL)
  } else NULL
  use_real_m <- !is.null(bm) && is.matrix(bm$X_bg) && nrow(bm$X_bg) >= max(40L, n) && ncol(bm$X_bg) >= 3L
  xy_obs <- .s05_project_xy_km(coords_geo); d_key <- paste0(floor(xy_obs[, 1L] / 10.0), "_", floor(xy_obs[, 2L] / 10.0))
  deme_sz <- as.integer(table(d_key)); u_dk <- unique(d_key); d_map <- match(d_key, u_dk)
  if (use_real_m) {
    X_bg_c <- bm$X_bg
    if (is.list(clamp_bounds) && length(clamp_bounds) > 0L && !is.null(colnames(X_bg_c))) {
      for (cc in intersect(names(clamp_bounds), colnames(X_bg_c))) {
        bd <- clamp_bounds[[cc]]
        if (length(bd) >= 2L && all(is.finite(bd[1:2])) && bd[2L] > bd[1L]) X_bg_c[, cc] <- pmin(bd[2L], pmax(bd[1L], X_bg_c[, cc]))
      }
    }
    keep_sd <- apply(X_bg_c, 2L, stats::sd) > 1e-8
    X_bg_c <- X_bg_c[, keep_sd, drop = FALSE]
    if (ncol(X_bg_c) >= 2L) {
      pca_m <- stats::prcomp(X_bg_c, center = TRUE, scale. = TRUE); M_ord <- pca_m$x[, seq_len(min(d, ncol(pca_m$x))), drop = FALSE]
      xy_m <- .s05_project_xy_km(bm$coords); null_src <- "Accessible_M_Spatial_Draws"
    } else use_real_m <- FALSE
  }
  if (!use_real_m) {
    d_xy <- if (length(u_dk) <= 300L) cbind(as.numeric(tapply(xy_obs[, 1L], d_map, mean)), as.numeric(tapply(xy_obs[, 2L], d_map, mean))) else {
      dc <- .s05_kmeans_ordered(xy_obs, 250L, seed = seed); d_map <- dc; cbind(as.numeric(tapply(xy_obs[, 1L], d_map, mean)), as.numeric(tapply(xy_obs[, 2L], d_map, mean)))
    }
    m_d <- nrow(d_xy); D_km <- as.matrix(stats::dist(d_xy))
    r_km <- max(15.0, min(250.0, 0.25 * stats::median(D_km[upper.tri(D_km)], na.rm = TRUE))); if (!is.finite(r_km)) r_km <- 50.0
    C_sp <- 0.20 * diag(1.0, m_d) + 0.80 * exp(-D_km / r_km); eg_s <- eigen(C_sp, symmetric = TRUE)
    L_sp <- eg_s$vectors %*% diag(sqrt(pmax(eg_s$values, 1e-6)), m_d, m_d)
    S_c <- stats::cov(ord_coords); S_c[!is.finite(S_c)] <- 0.0; S_c <- 0.90 * S_c + 0.10 * diag(pmax(diag(S_c), 1e-4), d, d)
    eg_c <- eigen(S_c, symmetric = TRUE); L_c <- eg_c$vectors %*% diag(sqrt(pmax(eg_c$values, 1e-6)), d, d)
    null_src <- "Spatial_Unimodal_StudentT_Copula"
  }
  eval_b <- function(b) .s05_rng_exec(as.integer(seed) + 1000L + as.integer(b), {
    X_b <- if (use_real_m) {
      idx_b <- integer(0); nm_m <- nrow(xy_m)
      for (sz in deme_sz) { c0 <- sample.int(nm_m, 1L); d2 <- (xy_m[, 1L] - xy_m[c0, 1L])^2 + (xy_m[, 2L] - xy_m[c0, 2L])^2; idx_b <- c(idx_b, order(d2)[seq_len(min(sz, nm_m))]) }
      M_ord[idx_b[seq_len(n)], , drop = FALSE]
    } else {
      Z_d <- (L_sp %*% matrix(stats::rnorm(nrow(L_sp) * d), nrow(L_sp), d))[d_map, , drop = FALSE]
      t_sc <- sqrt(12.0 / pmax(stats::rchisq(n, df = 12.0), 1.0))
      sweep((sqrt(0.45) * Z_d + sqrt(0.55) * matrix(stats::rnorm(n * d), n, d)) %*% t(L_c), 1L, t_sc, "*")
    }
    f1 <- tryCatch(mclust::Mclust(X_b, G = 1L, modelNames = model_names, prior = mclust::priorControl(), verbose = FALSE), error = function(e) NULL)
    fg <- tryCatch(mclust::Mclust(X_b, G = g_sel, modelNames = model_names, prior = mclust::priorControl(), verbose = FALSE), error = function(e) NULL)
    if (is.null(f1) || is.null(fg)) return(0.0)
    i1 <- tryCatch(as.numeric(mclust::icl(f1))[1L], error = function(e) as.numeric(f1$bic))
    ig <- tryCatch(as.numeric(mclust::icl(fg))[1L], error = function(e) as.numeric(fg$bic))
    if (is.finite(i1) && is.finite(ig)) ig - i1 else 0.0
  })
  env_b <- suppressWarnings(as.integer(Sys.getenv("PLANTMATICS_M_NULL_B", unset = "")))
  B_n <- if (is.finite(env_b) && env_b >= 9L) max(9L, min(as.integer(B), env_b)) else max(19L, as.integer(B))
  nw <- if (B_n >= 4L && exists("resolve_packera_workers", mode = "function")) resolve_packera_workers(64L, B_n) else 1L
  if (nw > 1L) gc(FALSE)
  d_null <- if (nw > 1L && exists("packera_mclapply", mode = "function")) unlist(packera_mclapply(seq_len(B_n), eval_b, mc.cores = nw), use.names = FALSE) else vapply(seq_len(B_n), eval_b, numeric(1))
  d_null <- d_null[is.finite(d_null)]; q95 <- if (length(d_null) >= 5L) as.numeric(stats::quantile(d_null, probs = 0.95, names = FALSE)) else 10.0
  p_null <- if (length(d_null) >= 5L && is.finite(obs_delta_icl)) (sum(d_null >= obs_delta_icl) + 1.0) / (length(d_null) + 1.0) else NA_real_
  list(delta_icl_obs = as.numeric(obs_delta_icl), delta_icl_q95 = round(q95, 3), null_p = round(p_null, 4), null_source = null_src, passes = is.finite(obs_delta_icl) && is.finite(q95) && (obs_delta_icl > q95))
}

compute_cliff_ord_moran_i <- function(rv, W, n_perm = 199L, seed = 42L) {
  rv <- as.numeric(rv); W <- as.matrix(W); n <- length(rv)
  if (n < 4L || nrow(W) != n || ncol(W) != n) return(list(moran_i = 0.0, expected_i = NA_real_, var_randomization = NA_real_, p_analytic = 1.0, p_perm = 1.0, p_value = 1.0))
  z <- rv - mean(rv, na.rm = TRUE); z[!is.finite(z)] <- 0.0; ss <- sum(z^2)
  diag(W) <- 0.0; W[!is.finite(W) | W < 0.0] <- 0.0
  rs <- rowSums(W); ok_r <- rs > 1e-12; if (any(ok_r)) W[ok_r, ] <- sweep(W[ok_r, , drop = FALSE], 1L, rs[ok_r], "/")
  S0 <- sum(W); E_I <- -1.0 / (n - 1.0)
  if (ss <= 1e-12 || S0 <= 1e-12) return(list(moran_i = 0.0, expected_i = E_I, var_randomization = NA_real_, p_analytic = 1.0, p_perm = 1.0, p_value = 1.0))
  I_obs <- as.numeric((n / S0) * sum(z * as.numeric(W %*% z)) / ss)
  S1 <- 0.5 * sum((W + t(W))^2); S2 <- sum((rowSums(W) + colSums(W))^2); b2 <- mean(z^4) / max((mean(z^2))^2, 1e-18)
  A <- n * ((n^2 - 3.0 * n + 3.0) * S1 - n * S2 + 3.0 * S0^2); B <- b2 * ((n^2 - n) * S1 - 2.0 * n * S2 + 6.0 * S0^2)
  C <- (n - 1.0) * (n - 2.0) * (n - 3.0) * S0^2; var_R <- if (C > 0.0) (A - B) / C - E_I^2 else NA_real_
  p_an <- if (is.finite(var_R) && var_R > 1e-12) 2.0 * stats::pnorm(-abs((I_obs - E_I) / sqrt(var_R))) else NA_real_
  np <- max(19L, as.integer(n_perm))
  I_perm <- .s05_rng_exec(seed, { Z_p <- replicate(np, z[sample.int(n)]); as.numeric((n / S0) * colSums(Z_p * (W %*% Z_p)) / ss) })
  p_pm <- (sum(abs(I_perm - E_I) >= abs(I_obs - E_I)) + 1.0) / (np + 1.0)
  list(moran_i = I_obs, expected_i = E_I, var_randomization = var_R, p_analytic = p_an, p_perm = p_pm, p_value = if (is.finite(p_an)) p_an else p_pm)
}

fit_oof_platt_calibrator <- function(y01, oof_p, ok_mask = NULL) {
  y <- as.numeric(y01); p <- as.numeric(oof_p); ok <- is.finite(y) & (y %in% c(0, 1)) & is.finite(p)
  if (!is.null(ok_mask)) ok <- ok & as.logical(ok_mask)
  clip_p <- function(x) pmin(1.0 - 1e-5, pmax(1e-5, as.numeric(x)))
  id_fn <- function(x) { out <- as.numeric(x); f <- is.finite(out); out[f] <- pmin(1.0, pmax(0.0, out[f])); out }
  if (sum(ok) < 10L || sum(y[ok] == 1) < 2L || sum(y[ok] == 0) < 2L) return(list(calibrated = FALSE, coef = c(0.0, 1.0), apply = id_fn))
  lp <- stats::qlogis(clip_p(p[ok])); if (stats::sd(lp) <= 1e-6) return(list(calibrated = FALSE, coef = c(0.0, 1.0), apply = id_fn))
  fit <- tryCatch(suppressWarnings(stats::glm(y[ok] ~ lp, family = stats::binomial())), error = function(e) NULL)
  cf <- if (!is.null(fit)) as.numeric(stats::coef(fit)) else c(NA_real_, NA_real_)
  if (length(cf) != 2L || any(!is.finite(cf)) || cf[2L] <= 0.0 || abs(cf[1L]) > 25.0 || cf[2L] > 25.0) return(list(calibrated = FALSE, coef = c(0.0, 1.0), apply = id_fn))
  b0 <- cf[1L]; b1 <- cf[2L]
  list(calibrated = TRUE, coef = c(b0, b1), apply = function(x) { out <- rep(NA_real_, length(x)); f <- is.finite(x); if (any(f)) out[f] <- stats::plogis(b0 + b1 * stats::qlogis(clip_p(x[f]))); out })
}

summarize_sgmc_corroboration <- function(df, group_col = "ecotype_regime") {
  empty <- list(n_mapped = 0L, n_groups = 0L, fisher_p = NA_real_, cramers_v = NA_real_, table = data.frame())
  if (!is.data.frame(df) || nrow(df) == 0L || !(group_col %in% names(df)) || !("sgmc_lithology_class" %in% names(df))) return(empty)
  grp <- trimws(as.character(df[[group_col]])); sg <- trimws(as.character(df$sgmc_lithology_class))
  ok <- !is.na(grp) & nzchar(grp) & !is.na(sg) & nzchar(sg) & !(tolower(sg) %in% c("na", "unknown", "unknown_lithology"))
  if (sum(ok) < 6L) return(empty)
  ct <- table(grp[ok], sg[ok])
  if (nrow(ct) < 2L || ncol(ct) < 2L) return(list(n_mapped = as.integer(sum(ok)), n_groups = as.integer(nrow(ct)), fisher_p = NA_real_, cramers_v = NA_real_, table = as.data.frame.matrix(ct)))
  fp <- .s05_rng_exec(42L, tryCatch(stats::fisher.test(ct, simulate.p.value = TRUE, B = 2000L)$p.value, error = function(e) NA_real_))
  chi <- tryCatch(suppressWarnings(as.numeric(stats::chisq.test(ct, correct = FALSE)$statistic)), error = function(e) NA_real_)
  cv <- if (is.finite(chi) && sum(ct) > 0L) sqrt(chi / (sum(ct) * max(1L, min(nrow(ct) - 1L, ncol(ct) - 1L)))) else NA_real_
  list(n_mapped = as.integer(sum(ok)), n_groups = as.integer(nrow(ct)), fisher_p = round(fp, 4), cramers_v = round(cv, 4), table = as.data.frame.matrix(ct))
}
