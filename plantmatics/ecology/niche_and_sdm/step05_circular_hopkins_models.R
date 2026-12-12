# ==============================================================================
# Step 05 Module: Circular von Mises Hopkins AICc Models & Phase Divergence Tests
# ==============================================================================
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
if (!exists("select_all_biome_circular_phenology_r", mode = "function") && file.exists("plantmatics/ecology/niche_and_sdm/step05_all_biome_phenology_utils.R")) {
  source("plantmatics/ecology/niche_and_sdm/step05_all_biome_phenology_utils.R")
}

doy_to_rad <- function(doy) 2.0 * pi * (as.numeric(doy) / 365.25)
wrap_rad <- function(d) atan2(sin(d), cos(d))

.norm_vm_w <- function(w, n) {
  if (n <= 0L) return(list(w_norm = numeric(0), n_eff = 0.0, w_raw = numeric(0)))
  if (is.null(w) || length(w) != n) return(list(w_norm = rep(1.0 / n, n), n_eff = as.numeric(n), w_raw = rep(1.0, n)))
  wv <- suppressWarnings(as.numeric(w)); wv[!is.finite(wv) | wv < 0.0] <- 0.0
  ws <- sum(wv)
  if (ws <= 1e-12) return(list(w_norm = rep(1.0 / n, n), n_eff = as.numeric(n), w_raw = rep(1.0, n)))
  list(w_norm = wv / ws, n_eff = (ws^2) / sum(wv^2), w_raw = wv)
}

estimate_von_mises_kappa <- function(R_bar, n = Inf) {
  rb <- suppressWarnings(as.numeric(R_bar)[1L]); n_val <- suppressWarnings(as.numeric(n)[1L])
  if (!is.finite(rb) || rb <= 0.0) return(0.0)
  rb <- min(max(rb, 0.0), 1.0 - 1e-8)
  k <- if (rb < 0.53) 2.0 * rb + rb^3 + (5.0 / 6.0) * rb^5
    else if (rb < 0.85) -0.4 + 1.39 * rb + 0.43 / (1.0 - rb)
    else 1.0 / max(1e-8, rb^3 - 4.0 * rb^2 + 3.0 * rb)
  for (iter in seq_len(6L)) {
    if (!is.finite(k) || k <= 1e-8) { k <- 1e-6; break }
    i0 <- besselI(k, nu = 0.0, expon.scaled = TRUE); i1 <- besselI(k, nu = 1.0, expon.scaled = TRUE)
    if (!is.finite(i0) || i0 <= 1e-300) break
    a1 <- i1 / i0; k_next <- k - (a1 - rb) / max(1e-12, 1.0 - a1 * a1 - (a1 / k))
    if (!is.finite(k_next)) break
    k <- min(500.0, max(1e-8, k_next))
  }
  if (is.finite(n_val) && n_val >= 2.0 && n_val < 15.0) {
    k <- if (k < 2.0) max(k - (2.0 / max(1e-6, n_val * k)), 0.0) else max(((n_val - 1.0)^3 * k) / (n_val^3 + n_val), 0.0)
  } else if (is.finite(n_val) && n_val < 2.0) k <- 0.0
  min(500.0, max(0.0, k))
}

loglik_von_mises <- function(theta, mu_hat, kappa, w = NULL) {
  th <- as.numeric(theta); ok <- is.finite(th)
  if (!any(ok)) return(0.0)
  th <- th[ok]; n_obs <- length(th)
  mu_val <- if (is.finite(mu_hat)) as.numeric(mu_hat)[1L] else 0.0
  kap <- if (is.finite(kappa)) as.numeric(kappa)[1L] else 0.0
  wn <- .norm_vm_w(if (!is.null(w) && length(w) == length(ok)) w[ok] else NULL, n_obs)
  if (kap <= 1e-8) return(-wn$n_eff * log(2.0 * pi))
  i0_sc <- max(1e-300, besselI(kap, nu = 0.0, expon.scaled = TRUE))
  wn$n_eff * (kap * sum(wn$w_norm * cos(th - mu_val)) - log(2.0 * pi) - (log(i0_sc) + kap))
}

run_rayleigh_uniformity_test <- function(theta) {
  th <- as.numeric(theta); th <- th[is.finite(th)]; n <- length(th)
  if (n == 0L) return(list(n = 0L, C_bar = NA_real_, S_bar = NA_real_, R_bar = NA_real_, Z = NA_real_, mu_hat = NA_real_, p_value = 1.0))
  c_bar <- mean(cos(th)); s_bar <- mean(sin(th)); r_bar <- sqrt(c_bar^2 + s_bar^2); r_n <- n * r_bar
  p_val <- min(1.0, max(0.0, exp(sqrt(max(0.0, 1.0 + 4.0 * n + 4.0 * (n - r_n) * (n + r_n))) - (1.0 + 2.0 * n))))
  list(n = as.integer(n), C_bar = c_bar, S_bar = s_bar, R_bar = r_bar, Z = n * (r_bar^2), mu_hat = atan2(s_bar, c_bar), p_value = p_val)
}

.extract_circ_cov <- function(df, candidates, lo = -Inf, hi = Inf) {
  hits <- intersect(candidates, names(df))
  if (length(hits) == 0L) return(rep(NA_real_, nrow(df)))
  v <- suppressWarnings(as.numeric(df[[hits[1L]]])); v[!is.finite(v) | v < lo | v > hi] <- NA_real_; v
}

.eval_vm_profile <- function(theta_obs, off_days, w = NULL, grp_f = NULL) {
  r <- theta_obs - (2.0 * pi / 365.25) * off_days
  wn <- .norm_vm_w(w, length(r))
  c_r <- sum(wn$w_norm * cos(r)); s_r <- sum(wn$w_norm * sin(r))
  mu_0 <- atan2(s_r, c_r); r_bar <- sqrt(c_r^2 + s_r^2)
  if (is.null(grp_f) || nlevels(grp_f) < 2L) {
    kap <- estimate_von_mises_kappa(r_bar, wn$n_eff)
    return(list(mu_0 = mu_0, kappa = kap, R_bar = r_bar, loglik = loglik_von_mises(r, mu_0, kap, w = wn$w_raw), n_eff = wn$n_eff))
  }
  g_lv <- levels(grp_f); mu_g <- numeric(length(g_lv)); c_align <- 0.0
  for (gi in seq_along(g_lv)) {
    ig <- which(as.integer(grp_f) == gi); wg <- .norm_vm_w(wn$w_raw[ig], length(ig))
    cg <- sum(wg$w_norm * cos(r[ig])); sg <- sum(wg$w_norm * sin(r[ig])); mu_g[gi] <- atan2(sg, cg)
    c_align <- c_align + sum(wn$w_norm[ig] * cos(r[ig] - mu_g[gi]))
  }
  kap_g <- estimate_von_mises_kappa(min(1.0 - 1e-8, max(0.0, c_align)), wn$n_eff)
  ll_g <- if (kap_g <= 1e-8) -wn$n_eff * log(2.0 * pi) else {
    i0_sc <- max(1e-300, besselI(kap_g, nu = 0.0, expon.scaled = TRUE))
    wn$n_eff * (kap_g * c_align - log(2.0 * pi) - (log(i0_sc) + kap_g))
  }
  list(mu_0 = mu_0, kappa = kap_g, R_bar = c_align, loglik = ll_g, n_eff = wn$n_eff)
}

.fit_thermal_anom_proj <- function(y_th, lat_c, elev_c, w_v, use_elev = FALSE) {
  ok <- is.finite(y_th) & is.finite(lat_c) & (!use_elev | is.finite(elev_c))
  if (sum(ok) < 6L) {
    m0 <- if (any(is.finite(y_th))) stats::median(y_th[is.finite(y_th)]) else 0.0
    return(list(b0 = m0, blat = 0.0, belev = 0.0, anom = ifelse(is.finite(y_th), y_th - m0, 0.0)))
  }
  X_d <- if (use_elev) cbind(1.0, lat_c[ok], elev_c[ok]) else cbind(1.0, lat_c[ok])
  sw <- sqrt(pmax(if (length(w_v) == length(y_th)) w_v[ok] else 1.0, 1e-6))
  cf <- tryCatch(qr.coef(qr(X_d * sw), y_th[ok] * sw), error = function(e) c(mean(y_th[ok]), 0.0, 0.0))
  cf[!is.finite(cf)] <- 0.0; b0 <- cf[1L]; bl <- cf[2L]; be <- if (use_elev && length(cf) >= 3L) cf[3L] else 0.0
  pred <- b0 + bl * lat_c + be * elev_c
  list(b0 = b0, blat = bl, belev = be, anom = ifelse(is.finite(y_th), y_th - pred, 0.0))
}

select_circular_hopkins_baseline_model <- function(flowering_df, obs_weights = NULL) {
  df_in <- as.data.frame(flowering_df, check.names = FALSE, stringsAsFactors = FALSE)
  lat_raw <- .extract_circ_cov(df_in, c("decimalLatitude", "latitude"), -90.0, 90.0)
  doy_raw <- .extract_circ_cov(df_in, c("doy"), 1.0, 366.0)
  ok <- is.finite(lat_raw) & is.finite(doy_raw)
  df_v <- df_in[ok, , drop = FALSE]; lat_v <- lat_raw[ok]; doy_v <- doy_raw[ok]; n <- length(lat_v)
  wn <- .norm_vm_w(if (!is.null(obs_weights) && length(obs_weights) == nrow(df_in)) obs_weights[ok] else NULL, n)
  w_v <- wn$w_raw; n_eff <- wn$n_eff
  pos_w <- w_v > 0.0; if (n > 0L && !any(pos_w)) pos_w <- rep(TRUE, n)

  if (n < 2L) {
    ray0 <- run_rayleigh_uniformity_test(if (n == 1L) doy_to_rad(doy_v) else numeric(0))
    mu_fb <- if (n == 1L) wrap_rad(doy_to_rad(doy_v[1L])) else 0.0
    tbl0 <- data.frame(Model = "M0_Constant_Phase", k_params = 2L, N = as.integer(n), LogLik = NA_real_, Kappa = 0.0,
                       Slope_Lat_d_per_deg = 0.0, AICc = NA_real_, Delta_AICc = NA_real_, Akaike_Weight = NA_real_,
                       Delta_AICc_vs_Hopkins1918 = NA_real_, stringsAsFactors = FALSE)
    return(list(
      selected_model = "M0_Constant_Phase", n = as.integer(n), n_eff = n_eff, mu_0 = mu_fb, kappa = 0.0,
      b_lat = 0.0, b_lon = 0.0, b_elev = 0.0, b_mat = 0.0, b_year = 0.0, b_vernal = 0.0,
      lat_ref = if (n == 1L) lat_v[1L] else 0.0, lon_ref = 0.0, elev_ref = 0.0, mat_ref = 0.0, year_ref = 1990.0,
      vernal_ref = 0.0, vernal_col = "", rayleigh_z = ray0$Z, rayleigh_p = ray0$p_value, r_bar = ray0$R_bar,
      is_uniform_null = TRUE, aicc_weight = NA_real_, delta_aicc_vs_hopkins1918 = NA_real_, model_selection_table = tbl0,
      predict_doy_rad = function(newdata_df) ifelse(is.finite(.extract_circ_cov(as.data.frame(newdata_df), c("decimalLatitude", "latitude"), -90.0, 90.0)), wrap_rad(mu_fb), NA_real_)
    ))
  }

  lon_v <- .extract_circ_cov(df_v, c("decimalLongitude", "longitude"), -180.0, 180.0)
  elev_v <- .extract_circ_cov(df_v, c("elevation_m", "elevation", "minimumElevationInMeters"), -500.0, 9000.0)
  mat_v <- .extract_circ_cov(df_v, c("bio1_temp_mean", "mat"), -60.0, 60.0)
  yr_v <- .extract_circ_cov(df_v, c("year"), 1750.0, 2100.0)
  theta_obs <- doy_to_rad(doy_v); ray <- run_rayleigh_uniformity_test(theta_obs)
  is_uniform_null <- isTRUE(is.finite(ray$p_value) && is.finite(ray$R_bar) && ray$p_value >= 0.05 && ray$R_bar < 0.15)

  med_or <- function(x, fb = 0.0) { f <- x[pos_w & is.finite(x)]; if (length(f) == 0L) f <- x[is.finite(x)]; if (length(f) > 0L) stats::median(f) else fb }
  lat_ref <- med_or(lat_v, 0.0); lon_ref <- med_or(lon_v, 0.0); elev_ref <- med_or(elev_v, 0.0)
  mat_ref <- med_or(mat_v, 0.0); yr_ref <- med_or(yr_v, 1990.0)
  # Strictly exclude constant-day vernal_photoperiod_doy105 (r > 0.999 with latitude); orthogonalize thermal covariates against (lat, elev)
  vernal_col <- if ((is.finite(lat_ref) && lat_ref >= 50.0) || (is.finite(elev_ref) && elev_ref >= 1500.0)) "bio10_mean_temp_warmest_qtr" else "bio11_mean_temp_coldest_qtr"
  vernal_v <- .extract_circ_cov(df_v, c(vernal_col), -60.0, 60.0); vernal_ref <- med_or(vernal_v, 0.0)

  lat_c <- lat_v - lat_ref
  lon_c <- ifelse(is.finite(lon_v), lon_v - lon_ref, 0.0); elev_c <- ifelse(is.finite(elev_v), elev_v - elev_ref, 0.0)
  yr_c <- ifelse(is.finite(yr_v), yr_v - yr_ref, 0.0)

  tax_grp <- NULL; k_tax <- 0L
  if ("species_standardized" %in% names(df_v)) {
    sp_c <- trimws(as.character(df_v$species_standardized))
    sp_c[is.na(sp_c) | !nzchar(sp_c) | tolower(sp_c) %in% c("unknown", "na", "packera sp. nov.")] <- ""
    tb_sp <- table(sp_c[nzchar(sp_c)]); ok_sp <- names(tb_sp[tb_sp >= 3L])
    if (length(ok_sp) >= 2L && n_eff > (length(ok_sp) + 6.0)) {
      sp_g <- ifelse(sp_c %in% ok_sp, sp_c, ok_sp[1L])
      tax_grp <- factor(sp_g); k_tax <- nlevels(tax_grp) - 1L
    }
  }

  m_list <- list()
  add_cand <- function(nm, k_p, prf, bl = 0.0, blo = 0.0, be = 0.0, bm = 0.0, by = 0.0, bv = 0.0) {
    m_list[[length(m_list) + 1L]] <<- list(name = nm, k = as.integer(k_p + k_tax), mu_0 = prf$mu_0, kappa = prf$kappa, loglik = prf$loglik,
                                           b_lat = as.numeric(bl), b_lon = as.numeric(blo), b_elev = as.numeric(be),
                                           b_mat = as.numeric(bm), b_year = as.numeric(by), b_vernal = as.numeric(bv))
  }

  n_pos <- sum(pos_w)
  has_cov <- function(v, min_n, min_f, min_sd) sum(is.finite(v[pos_w])) >= max(min_n, as.integer(ceiling(min_f * n_pos))) && is.finite(stats::sd(v[pos_w], na.rm = TRUE)) && stats::sd(v[pos_w], na.rm = TRUE) > min_sd
  has_elev <- has_cov(elev_v, 5L, 0.50, 5.0); has_lon <- has_cov(lon_v, 10L, 0.0, 0.5)
  mat_proj <- .fit_thermal_anom_proj(mat_v, lat_c, elev_c, w_v, use_elev = has_elev)
  vern_proj <- .fit_thermal_anom_proj(vernal_v, lat_c, elev_c, w_v, use_elev = has_elev)
  mat_c <- mat_proj$anom; vernal_c <- vern_proj$anom
  has_mat <- has_cov(mat_v, 10L, 0.50, 0.3) && is.finite(stats::sd(mat_c[pos_w], na.rm = TRUE)) && stats::sd(mat_c[pos_w], na.rm = TRUE) > 0.12
  has_yr <- has_cov(yr_v, 15L, 0.80, 4.999)
  has_vernal <- has_cov(vernal_v, 10L, 0.50, 0.3) && is.finite(stats::sd(vernal_c[pos_w], na.rm = TRUE)) && stats::sd(vernal_c[pos_w], na.rm = TRUE) > 0.12
  be_m1 <- if (has_elev) 4.00 / 121.92 else 0.0; blo_m1 <- if (has_lon) -0.80 else 0.0

  add_cand("M0_Constant_Phase", 2L, .eval_vm_profile(theta_obs, rep(0.0, n), w = w_v, grp_f = tax_grp))
  add_cand("M1_Hopkins_1918_Fixed", 2L, .eval_vm_profile(theta_obs, 4.00 * lat_c + be_m1 * elev_c + blo_m1 * lon_c, w = w_v, grp_f = tax_grp), bl = 4.00, blo = blo_m1, be = be_m1)

  calc_aicc <- function(ll, kp) if (n_eff > kp + 1.0 && is.finite(ll)) -2.0 * ll + 2.0 * kp + (2.0 * kp * (kp + 1.0)) / (n_eff - kp - 1.0) else Inf
  fit_vm_sub <- function(fixed_off, cov_specs, k_val, starts_fn, default_elev = be_m1, fit_lat = TRUE) {
    lbs <- c(if (fit_lat) -15.0 else numeric(0), vapply(cov_specs, function(s) s$lb, numeric(1)))
    ubs <- c(if (fit_lat)  25.0 else numeric(0), vapply(cov_specs, function(s) s$ub, numeric(1)))
    off_i <- if (fit_lat) 1L else 0L
    calc_off <- function(pc) { off <- fixed_off + (if (fit_lat) pc[1L] * lat_c else 0.0); for (idx in seq_along(cov_specs)) off <- off + pc[idx + off_i] * cov_specs[[idx]]$x; off }
    eval_fn <- function(par) { pc <- pmin(ubs, pmax(lbs, par)); .eval_vm_profile(theta_obs, calc_off(pc), w = w_v, grp_f = tax_grp)$loglik - 1e-4 * sum((par - pc)^2) }
    starts <- starts_fn(cov_specs); best_p <- pmin(ubs, pmax(lbs, starts[[1L]])); best_ll <- .eval_vm_profile(theta_obs, calc_off(best_p), w = w_v, grp_f = tax_grp)$loglik
    for (st in starts) {
      res_o <- tryCatch(stats::optim(st, eval_fn, method = "BFGS", control = list(fnscale = -1, maxit = 200L)), error = function(e) NULL)
      if (!is.null(res_o) && is.finite(res_o$value)) { pc <- pmin(ubs, pmax(lbs, res_o$par)); ll_ex <- .eval_vm_profile(theta_obs, calc_off(pc), w = w_v, grp_f = tax_grp)$loglik; if (is.finite(ll_ex) && ll_ex > best_ll) { best_ll <- ll_ex; best_p <- pc } }
    }
    b_ex <- c(lon = 0.0, elev = default_elev, mat = 0.0, year = 0.0, vernal = 0.0)
    for (idx in seq_along(cov_specs)) b_ex[cov_specs[[idx]]$nm] <- best_p[idx + off_i]
    list(k = as.integer(k_val), prf = .eval_vm_profile(theta_obs, calc_off(best_p), w = w_v, grp_f = tax_grp), aicc = calc_aicc(best_ll, k_val + k_tax),
         bl = if (fit_lat) best_p[1L] else 0.0, blo = unname(b_ex["lon"]), be = unname(b_ex["elev"]), bm = unname(b_ex["mat"]), by = unname(b_ex["year"]), bv = unname(b_ex["vernal"]))
  }

  lon_sp <- list(nm = "lon", x = lon_c, lb = -5.0, ub = 5.0, p_init = -0.80)
  yr_sp <- list(nm = "year", x = yr_c, lb = -1.5, ub = 1.5, p_init = -0.08)
  elev_sp <- list(nm = "elev", x = elev_c, lb = -0.05, ub = 0.10, p_init = 4.0 / 121.92)
  mat_sp <- list(nm = "mat", x = mat_c, lb = -15.0, ub = 5.0, p_init = -2.0)

  # Estimate longitude freely in M2..M4 (fixed -0.80 d/deg E is restricted strictly to M1_Hopkins_1918_Fixed)
  b_lat_m2 <- 0.0; lat_sd <- stats::sd(lat_v[pos_w], na.rm = TRUE); has_lat_var <- is.finite(lat_sd) && lat_sd > 0.05
  if (n >= 10L && has_lat_var) {
    base_off <- be_m1 * elev_c; g_lat <- seq(-15.0, 25.0, by = 0.25)
    b_init <- g_lat[which.max(vapply(g_lat, function(bl) .eval_vm_profile(theta_obs, bl * lat_c + base_off, w = w_v, grp_f = tax_grp)$loglik, numeric(1)))]
    b_lat_m2 <- as.numeric(stats::optimize(function(bl) .eval_vm_profile(theta_obs, bl * lat_c + base_off, w = w_v, grp_f = tax_grp)$loglik, interval = c(max(-15.0, b_init - 1.0), min(25.0, b_init + 1.0)), maximum = TRUE)$maximum)
    if (has_lon && n_eff > 5.0) {
      w2 <- fit_vm_sub(base_off, list(lon_sp), 4L, function(cs) list(c(b_lat_m2, 0.0), c(4.0, -0.80)), default_elev = be_m1)
      b_lat_m2 <- w2$bl; add_cand("M2_Empirical_Lat", w2$k, w2$prf, bl = w2$bl, blo = w2$blo, be = w2$be)
    } else add_cand("M2_Empirical_Lat", 3L, .eval_vm_profile(theta_obs, b_lat_m2 * lat_c + base_off, w = w_v, grp_f = tax_grp), bl = b_lat_m2, blo = 0.0, be = be_m1)
  }

  if (n >= 18L && has_lat_var && (has_elev || has_mat || has_yr)) {
    sub_vars <- list(); lon_l <- if (has_lon) list(lon_sp) else list()
    if (has_yr && n_eff > 5.0) { cs_3a <- c(lon_l, list(yr_sp)); sub_vars[[1L]] <- fit_vm_sub(be_m1 * elev_c, cs_3a, 3L + length(cs_3a), function(cs) list(c(b_lat_m2, rep(0.0, length(cs))), c(4.0, vapply(cs, `[[`, numeric(1), "p_init")))) }
    if (n >= 25L && (has_elev || has_mat)) {
      cs_3b <- c(lon_l, if (has_elev) list(elev_sp) else list(), if (has_mat) list(mat_sp) else list(), if (has_yr) list(yr_sp) else list())
      sub_vars[[length(sub_vars) + 1L]] <- fit_vm_sub(rep(0.0, n), cs_3b, 3L + length(cs_3b), function(cs) list(c(b_lat_m2, rep(0.0, length(cs))), c(4.0, vapply(cs, `[[`, numeric(1), "p_init"))), default_elev = if (has_elev) 0.0 else be_m1)
    }
    if (length(sub_vars) > 0L) { w3 <- sub_vars[[which.min(vapply(sub_vars, `[[`, numeric(1), "aicc"))]]; add_cand("M3_Empirical_TopoClimate_Year", w3$k, w3$prf, bl = w3$bl, blo = w3$blo, be = w3$be, bm = w3$bm, by = w3$by) }
  }

  if (has_vernal && n >= 12L && n_eff > 5.0) {
    vern_sp <- list(nm = "vernal", x = vernal_c, lb = -15.0, ub = 10.0, p_init = -2.5); lon_l <- if (has_lon) list(lon_sp) else list()
    cs_full <- c(lon_l, if (has_elev) list(elev_sp) else list(), list(vern_sp), if (has_yr) list(yr_sp) else list())
    mk_m4_st <- function(cs) { lp <- if (has_lat_var) b_lat_m2 else numeric(0); l4 <- if (has_lat_var) 4.0 else numeric(0); list(c(lp, rep(0.0, length(cs))), c(l4, vapply(cs, `[[`, numeric(1), "p_init")), c(lp, ifelse(vapply(cs, `[[`, character(1), "nm") == "vernal", 2.0, 0.0))) }
    k_base <- if (has_lat_var) 3L else 2L
    m4_cands <- list(fit_vm_sub(rep(0.0, n), cs_full, k_base + length(cs_full), mk_m4_st, default_elev = 0.0, fit_lat = has_lat_var))
    if (length(cs_full) > length(lon_l) + 1L) { cs_m4b <- c(lon_l, list(vern_sp)); m4_cands[[2L]] <- fit_vm_sub(be_m1 * elev_c, cs_m4b, k_base + length(cs_m4b), mk_m4_st, default_elev = be_m1, fit_lat = has_lat_var) }
    w4 <- m4_cands[[which.min(vapply(m4_cands, `[[`, numeric(1), "aicc"))]]; add_cand("M4_Vernal_Photoperiod_Thermal", w4$k, w4$prf, bl = w4$bl, blo = w4$blo, be = w4$be, bm = 0.0, by = w4$by, bv = w4$bv)
  }

  aiccs <- vapply(m_list, function(m) calc_aicc(m$loglik, m$k), numeric(1)); fin_aicc <- is.finite(aiccs)
  best_idx <- if (any(fin_aicc)) which.min(aiccs) else 1L; min_aicc <- if (any(fin_aicc)) min(aiccs[fin_aicc]) else NA_real_
  delta_aicc <- if (is.finite(min_aicc)) aiccs - min_aicc else rep(NA_real_, length(m_list))
  raw_w <- ifelse(is.finite(delta_aicc), exp(-0.5 * pmin(delta_aicc, 500.0)), 0.0)
  aw <- if (sum(raw_w) > 0.0) raw_w / sum(raw_w) else rep(NA_real_, length(m_list))
  m1_idx <- which(vapply(m_list, function(m) m$name == "M1_Hopkins_1918_Fixed", logical(1)))[1L]
  aicc_m1 <- if (!is.na(m1_idx)) aiccs[m1_idx] else NA_real_
  d_m1 <- if (is.finite(aicc_m1)) aiccs - aicc_m1 else rep(NA_real_, length(m_list))
  sel <- m_list[[best_idx]]
  sel_tbl <- data.frame(
    Model = vapply(m_list, function(m) m$name, character(1)), k_params = vapply(m_list, function(m) m$k, integer(1)),
    N = rep(as.integer(n), length(m_list)), LogLik = round(vapply(m_list, function(m) m$loglik, numeric(1)), 4),
    Kappa = round(vapply(m_list, function(m) m$kappa, numeric(1)), 4), Slope_Lat_d_per_deg = round(vapply(m_list, function(m) m$b_lat, numeric(1)), 4),
    AICc = round(aiccs, 4), Delta_AICc = round(delta_aicc, 4), Akaike_Weight = round(aw, 6),
    Delta_AICc_vs_Hopkins1918 = round(d_m1, 4), stringsAsFactors = FALSE
  )

  rad_per_day <- 2.0 * pi / 365.25
  predict_doy_rad <- function(newdata_df) {
    nd <- as.data.frame(newdata_df, check.names = FALSE, stringsAsFactors = FALSE)
    if (nrow(nd) == 0L) return(numeric(0))
    qlat <- .extract_circ_cov(nd, c("decimalLatitude", "latitude"), -90.0, 90.0)
    qlon <- .extract_circ_cov(nd, c("decimalLongitude", "longitude"), -180.0, 180.0)
    qelev <- .extract_circ_cov(nd, c("elevation_m", "elevation", "minimumElevationInMeters"), -500.0, 9000.0)
    qmat <- .extract_circ_cov(nd, c("bio1_temp_mean", "mat"), -60.0, 60.0)
    qyr <- .extract_circ_cov(nd, c("year"), 1750.0, 2100.0)
    qvernal <- if (nzchar(vernal_col)) .extract_circ_cov(nd, c(vernal_col), -60.0, 60.0) else rep(NA_real_, nrow(nd))
    qlc <- qlat - lat_ref; qec <- ifelse(is.finite(qelev), qelev - elev_ref, 0.0)
    qmat_anom <- ifelse(is.finite(qmat), qmat - (mat_proj$b0 + mat_proj$blat * qlc + mat_proj$belev * qec), 0.0)
    qvern_anom <- ifelse(is.finite(qvernal), qvernal - (vern_proj$b0 + vern_proj$blat * qlc + vern_proj$belev * qec), 0.0)
    off_q <- sel$b_lat * qlc + ifelse(is.finite(qlon), sel$b_lon * (qlon - lon_ref), 0.0) +
             sel$b_elev * qec + sel$b_mat * qmat_anom +
             ifelse(is.finite(qyr), sel$b_year * (qyr - yr_ref), 0.0) + sel$b_vernal * qvern_anom
    ifelse(is.finite(qlat), wrap_rad(sel$mu_0 + rad_per_day * off_q), NA_real_)
  }
  list(
    selected_model = sel$name, n = as.integer(n), n_eff = n_eff, mu_0 = sel$mu_0, kappa = sel$kappa,
    b_lat = sel$b_lat, b_lon = sel$b_lon, b_elev = sel$b_elev, b_mat = sel$b_mat, b_year = sel$b_year, b_vernal = sel$b_vernal,
    lat_ref = lat_ref, lon_ref = lon_ref, elev_ref = elev_ref, mat_ref = mat_ref, year_ref = yr_ref,
    vernal_ref = vernal_ref, vernal_col = vernal_col, rayleigh_z = ray$Z, rayleigh_p = ray$p_value, r_bar = ray$R_bar,
    is_uniform_null = is_uniform_null, aicc_weight = as.numeric(aw[best_idx]), delta_aicc_vs_hopkins1918 = as.numeric(d_m1[best_idx]),
    model_selection_table = sel_tbl, predict_doy_rad = predict_doy_rad
  )
}

run_circular_multigroup_phase_test <- function(theta_vec, group_vec, B = 999L, seed = 42L, coords = NULL, deme_id = NULL, deme_km = 15.0) {
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({ if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv) else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv) }, add = TRUE)
  set.seed(as.integer(seed))

  th_raw <- suppressWarnings(as.numeric(theta_vec)); gr_raw <- as.character(group_vec)
  keep <- is.finite(th_raw) & !is.na(gr_raw) & nzchar(gr_raw)
  th_f <- th_raw[keep]; gr_f <- gr_raw[keep]; tab <- table(gr_f); valid_grps <- names(tab)[tab >= 3L]
  keep_g <- gr_f %in% valid_grps; th <- th_f[keep_g]; grp <- factor(gr_f[keep_g], levels = valid_grps)
  s <- nlevels(grp); n_tot <- length(th)
  if (s < 2L || n_tot < (s + 2L)) return(list(watson_f = NA_real_, watson_p = NA_real_, perm_p = NA_real_, n_groups = as.integer(s), n_obs = as.integer(n_tot), groups = valid_grps, block_permuted = FALSE))

  mat_cs <- cbind(cos(th), sin(th)); g_idx <- as.integer(grp)
  rs_obs <- rowsum(mat_cs, g_idx, reorder = FALSE); sum_rg <- sum(sqrt(rs_obs[, 1L]^2 + rs_obs[, 2L]^2))
  r_tot <- sqrt(sum(mat_cs[, 1L])^2 + sum(mat_cs[, 2L])^2)
  kap_w <- estimate_von_mises_kappa(min(1.0 - 1e-8, max(0.0, sum_rg / n_tot)), n_tot)
  if (kap_w > 1e-4 && (n_tot - sum_rg) > 1e-10) {
    watson_f <- max(0.0, (1.0 + 3.0 / (8.0 * kap_w)) * ((n_tot - s) * (sum_rg - r_tot)) / ((s - 1.0) * (n_tot - sum_rg)))
    watson_p <- stats::pf(watson_f, df1 = s - 1.0, df2 = n_tot - s, lower.tail = FALSE)
  } else { watson_f <- 0.0; watson_p <- 1.0 }

  # Block-permute across 15 km spatial demes when coordinates or deme_id are supplied
  blk_map <- NULL; blk_grp <- NULL; use_blk <- FALSE
  dm_vec <- if (!is.null(deme_id) && length(deme_id) == length(th_raw)) {
    as.character(deme_id)[keep][keep_g]
  } else if (!is.null(coords) && nrow(as.matrix(coords)) == length(th_raw)) {
    cm <- as.matrix(coords)[keep, , drop = FALSE][keep_g, , drop = FALSE]
    lo <- suppressWarnings(as.numeric(cm[, 1L])); la <- suppressWarnings(as.numeric(cm[, 2L]))
    d_deg <- max(1.0, as.numeric(deme_km)) / 111.32
    ifelse(is.finite(lo) & is.finite(la), paste0(floor(la / d_deg), "_", floor(lo / (d_deg / pmax(0.25, cos(la * pi / 180.0))))), paste0("r_", seq_len(n_tot)))
  } else NULL
  if (!is.null(dm_vec)) {
    blk_id <- paste0(dm_vec, "__", g_idx); u_blk <- unique(blk_id)
    if (length(u_blk) >= 4L) { blk_map <- match(blk_id, u_blk); blk_grp <- g_idx[match(u_blk, blk_id)]; use_blk <- length(unique(blk_grp)) >= 2L }
  }

  obs_stat <- sum_rg - r_tot; B_int <- max(1L, as.integer(B))
  perms <- if (use_blk) replicate(B_int, blk_grp[sample.int(length(blk_grp))][blk_map], simplify = FALSE) else replicate(B_int, g_idx[sample.int(n_tot)], simplify = FALSE)
  eval_idx <- function(idx_v) sum(vapply(idx_v, function(b) {
    rs_b <- rowsum(mat_cs, perms[[b]], reorder = FALSE)
    st <- sum(sqrt(rs_b[, 1L]^2 + rs_b[, 2L]^2)) - r_tot; is.finite(st) && st >= (obs_stat - 1e-12)
  }, logical(1)))
  nw_c <- if (B_int >= 99L && (B_int * n_tot) >= 150000L && exists("plantmatics_par_lapply", mode = "function") && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(64L, ceiling(B_int / 250L)) else 1L
  n_ge <- if (nw_c > 1L) sum(unlist(plantmatics_par_lapply(parallel::splitIndices(B_int, nw_c), eval_idx, mc.cores = nw_c), use.names = FALSE)) else eval_idx(seq_len(B_int))
  list(watson_f = watson_f, watson_p = watson_p, perm_p = (n_ge + 1.0) / (B_int + 1.0), n_groups = as.integer(s), n_obs = as.integer(n_tot), groups = valid_grps, block_permuted = use_blk)
}
