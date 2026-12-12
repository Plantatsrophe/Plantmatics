# ==============================================================================
# Module: plantmatics/ecology/niche_and_sdm/step05_all_biome_phenology_utils.R
# All-Biome Circular Phenology Engine:
#   - Hemisphere-unwrapped solar declination alignment (Austral Dec-Feb floras)
#   - Mediterranean & monsoonal moisture-pulse covariates (M5)
#   - Deterministic 2-component bimodal von Mises EM mixture (M6) for tropical
#     and Andean bimodal flowering/sporulation cohorts.
# Pure POSIX ERE compliant.
# ==============================================================================
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)

.s05_ab_extract_col <- function(df, candidates, lo = -Inf, hi = Inf) {
  hits <- intersect(candidates, names(df))
  if (length(hits) == 0L) return(rep(NA_real_, nrow(df)))
  v <- suppressWarnings(as.numeric(df[[hits[1L]]]))
  v[!is.finite(v) | v < lo | v > hi] <- NA_real_
  v
}

classify_phenology_biome_regime_r <- function(df) {
  if (!is.data.frame(df) || nrow(df) == 0L) return("north_temperate")
  lat <- .s05_ab_extract_col(df, c("decimalLatitude", "latitude"), -90.0, 90.0)
  ok_lat <- is.finite(lat)
  if (!any(ok_lat)) return("north_temperate")
  la <- lat[ok_lat]
  trop_frac <- mean(abs(la) <= 23.5)
  med_lat <- stats::median(la)
  if (trop_frac >= 0.60) return("tropical_bimodal_monsoon")
  if (med_lat <= -23.5) return("south_temperate_austral")
  bio15 <- .s05_ab_extract_col(df, c("bio15_precip_seasonality", "bio15"), 0.0, 300.0)
  bio18 <- .s05_ab_extract_col(df, c("bio18_precip_warmest_qtr", "bio18"), 0.0, 10000.0)
  bio19 <- .s05_ab_extract_col(df, c("bio19_precip_coldest_qtr", "bio19"), 0.0, 10000.0)
  if (abs(med_lat) >= 24.0 && abs(med_lat) <= 44.0 &&
      any(is.finite(bio15)) && stats::median(bio15, na.rm = TRUE) >= 55.0 &&
      any(is.finite(bio18)) && any(is.finite(bio19)) &&
      stats::median(bio19, na.rm = TRUE) > 1.5 * max(1.0, stats::median(bio18, na.rm = TRUE))) {
    return("mediterranean_winter_wet")
  }
  "north_temperate"
}

compute_solar_declination_and_moisture_covariates_r <- function(df) {
  n <- if (is.data.frame(df)) nrow(df) else 0L
  if (n == 0L) {
    return(data.frame(
      hemisphere_sign = numeric(0), poleward_lat = numeric(0),
      solar_aligned_rad = numeric(0), solar_declination_deg = numeric(0),
      moisture_pulse_index = numeric(0), stringsAsFactors = FALSE
    ))
  }
  lat <- .s05_ab_extract_col(df, c("decimalLatitude", "latitude"), -90.0, 90.0)
  doy <- .s05_ab_extract_col(df, c("doy"), 1.0, 366.0)
  bio15 <- .s05_ab_extract_col(df, c("bio15_precip_seasonality", "bio15"), 0.0, 300.0)
  bio16 <- .s05_ab_extract_col(df, c("bio16_precip_wettest_qtr", "bio16"), 0.0, 10000.0)
  bio17 <- .s05_ab_extract_col(df, c("bio17_precip_driest_qtr", "bio17"), 0.0, 10000.0)
  hemi <- ifelse(is.finite(lat) & lat < 0.0, -1.0, 1.0)
  pole_lat <- abs(lat)
  th_raw <- 2.0 * pi * (doy / 365.25)
  th_sol <- atan2(sin(th_raw + ifelse(hemi < 0.0, pi, 0.0)), cos(th_raw + ifelse(hemi < 0.0, pi, 0.0)))
  # Standard Cooper solar declination approximation (degrees)
  decl_deg <- 23.45 * sin(2.0 * pi * ((284.0 + doy) / 365.25)) * hemi
  # Dimensionless moisture-pulse contrast combining seasonality and wet-to-dry ratio
  wet_dry <- ifelse(is.finite(bio16) & is.finite(bio17), log1p(bio16) - log1p(bio17), NA_real_)
  mp_idx <- ifelse(
    is.finite(bio15) & is.finite(wet_dry),
    0.5 * (bio15 / 100.0) + 0.5 * wet_dry,
    ifelse(is.finite(bio15), bio15 / 100.0, wet_dry)
  )
  data.frame(
    hemisphere_sign = hemi,
    poleward_lat = pole_lat,
    solar_aligned_rad = th_sol,
    solar_declination_deg = decl_deg,
    moisture_pulse_index = mp_idx,
    stringsAsFactors = FALSE
  )
}

.vm_log_density_r <- function(theta, mu, kappa) {
  k <- max(1e-6, min(500.0, as.numeric(kappa)))
  i0_sc <- max(1e-300, besselI(k, nu = 0.0, expon.scaled = TRUE))
  k * cos(theta - mu) - log(2.0 * pi) - (log(i0_sc) + k)
}

.est_vm_kappa_ab <- function(r_bar, n_eff) {
  if (exists("estimate_von_mises_kappa", mode = "function")) {
    return(estimate_von_mises_kappa(r_bar, n_eff))
  }
  rb <- min(max(as.numeric(r_bar), 0.0), 1.0 - 1e-8)
  if (rb < 0.53) 2.0 * rb + rb^3 else if (rb < 0.85) -0.4 + 1.39 * rb + 0.43 / (1.0 - rb) else 1.0 / max(1e-8, rb^3 - 4.0 * rb^2 + 3.0 * rb)
}

fit_bimodal_von_mises_mixture_r <- function(theta, w = NULL, max_iter = 45L, tol = 1e-6) {
  th <- suppressWarnings(as.numeric(theta))
  ok <- is.finite(th)
  if (sum(ok) < 8L) {
    return(list(
      converged = FALSE, n = sum(ok), loglik = NA_real_, aicc = Inf,
      unimodal_aicc = Inf, delta_aicc_vs_unimodal = 0.0,
      pi_1 = 0.5, mu_1 = NA_real_, mu_2 = NA_real_, kappa_1 = 0.0, kappa_2 = 0.0,
      peak_separation_days = 0.0, is_bimodal_supported = FALSE, component = rep(1L, length(th))
    ))
  }
  th_v <- th[ok]; n <- length(th_v)
  wv <- if (!is.null(w) && length(w) == length(th)) suppressWarnings(as.numeric(w[ok])) else rep(1.0, n)
  wv[!is.finite(wv) | wv <= 0.0] <- 0.0
  if (sum(wv) <= 1e-12) wv <- rep(1.0, n)
  wn <- wv / sum(wv)
  n_eff <- (sum(wv)^2) / sum(wv^2)

  # Unimodal von Mises baseline
  c1 <- sum(wn * cos(th_v)); s1 <- sum(wn * sin(th_v))
  mu_u <- atan2(s1, c1); r_u <- sqrt(c1^2 + s1^2)
  k_u <- .est_vm_kappa_ab(r_u, n_eff)
  ll_u <- n_eff * sum(wn * .vm_log_density_r(th_v, mu_u, k_u))
  calc_aicc <- function(ll, kp) if (n_eff > kp + 1.0 && is.finite(ll)) -2.0 * ll + 2.0 * kp + (2.0 * kp * (kp + 1.0)) / (n_eff - kp - 1.0) else Inf
  aicc_u <- calc_aicc(ll_u, 2L)

  # Deterministic bimodal initialization from 2nd circular harmonic axis
  c2 <- sum(wn * cos(2.0 * th_v)); s2 <- sum(wn * sin(2.0 * th_v))
  ang_half <- 0.5 * atan2(s2, c2)
  cand_starts <- list(
    c(ang_half, atan2(sin(ang_half + pi), cos(ang_half + pi))),
    c(mu_u - pi / 2.0, mu_u + pi / 2.0)
  )
  best <- NULL
  for (st in cand_starts) {
    mu1 <- atan2(sin(st[1L]), cos(st[1L]))
    mu2 <- atan2(sin(st[2L]), cos(st[2L]))
    k1 <- max(2.0, k_u + 1.5); k2 <- max(2.0, k_u + 1.5)
    p1 <- 0.5; prev_ll <- -Inf
    for (it in seq_len(as.integer(max_iter))) {
      ld1 <- log(max(1e-4, p1)) + .vm_log_density_r(th_v, mu1, k1)
      ld2 <- log(max(1e-4, 1.0 - p1)) + .vm_log_density_r(th_v, mu2, k2)
      m_ld <- pmax(ld1, ld2)
      lse <- m_ld + log(exp(ld1 - m_ld) + exp(ld2 - m_ld))
      ll_cur <- n_eff * sum(wn * lse)
      g1 <- exp(ld1 - lse); g2 <- 1.0 - g1
      w1 <- wn * g1; w2 <- wn * g2
      s_w1 <- sum(w1); s_w2 <- sum(w2)
      if (s_w1 < 1e-4 || s_w2 < 1e-4) break
      p1 <- min(0.95, max(0.05, s_w1))
      w1n <- w1 / s_w1; w2n <- w2 / s_w2
      c_1 <- sum(w1n * cos(th_v)); s_1 <- sum(w1n * sin(th_v))
      c_2 <- sum(w2n * cos(th_v)); s_2 <- sum(w2n * sin(th_v))
      mu1 <- atan2(s_1, c_1); mu2 <- atan2(s_2, c_2)
      k1 <- max(0.25, min(150.0, .est_vm_kappa_ab(sqrt(c_1^2 + s_1^2), n_eff * s_w1)))
      k2 <- max(0.25, min(150.0, .est_vm_kappa_ab(sqrt(c_2^2 + s_2^2), n_eff * s_w2)))
      if (is.finite(prev_ll) && abs(ll_cur - prev_ll) < tol) break
      prev_ll <- ll_cur
    }
    ld1 <- log(max(1e-4, p1)) + .vm_log_density_r(th_v, mu1, k1)
    ld2 <- log(max(1e-4, 1.0 - p1)) + .vm_log_density_r(th_v, mu2, k2)
    m_ld <- pmax(ld1, ld2)
    ll_f <- n_eff * sum(wn * (m_ld + log(exp(ld1 - m_ld) + exp(ld2 - m_ld))))
    if (is.null(best) || (is.finite(ll_f) && ll_f > best$loglik)) {
      comp_v <- ifelse(ld1 >= ld2, 1L, 2L)
      best <- list(loglik = ll_f, pi_1 = p1, mu_1 = mu1, mu_2 = mu2, kappa_1 = k1, kappa_2 = k2, comp_v = comp_v)
    }
  }
  aicc_b <- calc_aicc(best$loglik, 5L)
  sep_rad <- abs(atan2(sin(best$mu_1 - best$mu_2), cos(best$mu_1 - best$mu_2)))
  sep_days <- sep_rad * (365.25 / (2.0 * pi))
  d_aicc <- if (is.finite(aicc_u) && is.finite(aicc_b)) (aicc_u - aicc_b) else 0.0
  min_pi <- min(best$pi_1, 1.0 - best$pi_1)
  is_bimod <- isTRUE(d_aicc >= 4.0 && sep_days >= 60.0 && min_pi >= 0.15)
  comp_full <- rep(NA_integer_, length(th)); comp_full[ok] <- best$comp_v
  list(
    converged = TRUE, n = n, loglik = best$loglik, aicc = aicc_b,
    unimodal_aicc = aicc_u, delta_aicc_vs_unimodal = round(d_aicc, 4),
    pi_1 = round(best$pi_1, 4), mu_1 = best$mu_1, mu_2 = best$mu_2,
    kappa_1 = round(best$kappa_1, 4), kappa_2 = round(best$kappa_2, 4),
    peak_separation_days = round(sep_days, 2),
    is_bimodal_supported = is_bimod, component = comp_full
  )
}

select_all_biome_circular_phenology_r <- function(flowering_df, obs_weights = NULL, allow_bimodal = TRUE) {
  df_in <- as.data.frame(flowering_df, check.names = FALSE, stringsAsFactors = FALSE)
  regime <- classify_phenology_biome_regime_r(df_in)
  covs <- compute_solar_declination_and_moisture_covariates_r(df_in)
  doy_v <- .s05_ab_extract_col(df_in, c("doy"), 1.0, 366.0)
  lat_v <- .s05_ab_extract_col(df_in, c("decimalLatitude", "latitude"), -90.0, 90.0)
  ok <- is.finite(doy_v) & is.finite(lat_v)

  if (regime == "north_temperate" && exists("select_circular_hopkins_baseline_model", mode = "function")) {
    base_fit <- select_circular_hopkins_baseline_model(df_in, obs_weights = obs_weights)
    base_fit$biome_regime <- regime
    base_fit$hemisphere_unwrapped <- FALSE
    base_fit$bimodal_fit <- if (isTRUE(allow_bimodal) && sum(ok) >= 12L) fit_bimodal_von_mises_mixture_r(2.0 * pi * (doy_v[ok] / 365.25)) else NULL
    return(base_fit)
  }

  # Transform Southern Hemisphere cohorts to poleward latitude and solar-aligned DOY (unwrapping Dec-Feb cleanly)
  df_work <- df_in
  is_austral <- (regime == "south_temperate_austral")
  if (is_austral) {
    lat_col <- intersect(c("decimalLatitude", "latitude"), names(df_work))[1L]
    if (!is.na(lat_col)) df_work[[lat_col]] <- abs(suppressWarnings(as.numeric(df_work[[lat_col]])))
    doy_shift <- ((doy_v + 182.625 - 1.0) %% 365.25) + 1.0
    df_work$doy <- doy_shift
  }

  base_fit <- if (exists("select_circular_hopkins_baseline_model", mode = "function")) {
    select_circular_hopkins_baseline_model(df_work, obs_weights = obs_weights)
  } else {
    list(selected_model = "M0_Constant_Phase", mu_0 = 0.0, kappa = 0.0, b_lat = 0.0, model_selection_table = data.frame(), predict_doy_rad = function(nd) rep(0.0, nrow(nd)))
  }

  # Evaluate M5 Moisture-Pulse Thermal circular model when moisture_pulse_index varies
  th_work <- 2.0 * pi * (suppressWarnings(as.numeric(df_work$doy[ok])) / 365.25)
  mp_ok <- covs$moisture_pulse_index[ok]
  m5_fit <- NULL
  if (sum(is.finite(mp_ok)) >= 10L && isTRUE(stats::sd(mp_ok, na.rm = TRUE) > 0.05)) {
    mp_ref <- stats::median(mp_ok, na.rm = TRUE)
    mp_c <- ifelse(is.finite(mp_ok), mp_ok - mp_ref, 0.0)
    w_ok <- if (!is.null(obs_weights) && length(obs_weights) == nrow(df_in)) obs_weights[ok] else rep(1.0, sum(ok))
    eval_m5 <- function(bm) {
      r <- th_work - (2.0 * pi / 365.25) * (bm * mp_c)
      wn <- w_ok / max(sum(w_ok), 1e-12); neff <- (sum(w_ok)^2) / max(sum(w_ok^2), 1e-12)
      cr <- sum(wn * cos(r)); sr <- sum(wn * sin(r)); mu0 <- atan2(sr, cr)
      kap <- .est_vm_kappa_ab(sqrt(cr^2 + sr^2), neff)
      ll <- neff * sum(wn * .vm_log_density_r(r, mu0, kap))
      list(mu_0 = mu0, kappa = kap, loglik = ll, n_eff = neff)
    }
    opt_m5 <- stats::optimize(function(bm) eval_m5(bm)$loglik, interval = c(-90.0, 90.0), maximum = TRUE)
    p5 <- eval_m5(opt_m5$maximum)
    aicc5 <- if (p5$n_eff > 4.0) -2.0 * p5$loglik + 6.0 + 24.0 / (p5$n_eff - 4.0) else Inf
    m5_fit <- list(b_moisture = opt_m5$maximum, mp_ref = mp_ref, mu_0 = p5$mu_0, kappa = p5$kappa, loglik = p5$loglik, aicc = aicc5)
  }

  bimod_fit <- if (isTRUE(allow_bimodal) && sum(ok) >= 12L) {
    fit_bimodal_von_mises_mixture_r(2.0 * pi * (doy_v[ok] / 365.25), w = if (!is.null(obs_weights) && length(obs_weights) == nrow(df_in)) obs_weights[ok] else NULL)
  } else NULL

  base_aicc <- if (is.data.frame(base_fit$model_selection_table) && "AICc" %in% names(base_fit$model_selection_table)) {
    min(base_fit$model_selection_table$AICc, na.rm = TRUE)
  } else Inf
  sel_mod <- as.character(base_fit$selected_model)[1L]
  if (is_austral) sel_mod <- paste0(sel_mod, "_Austral_Unwrapped")
  if (!is.null(m5_fit) && is.finite(m5_fit$aicc) && m5_fit$aicc + 2.0 < base_aicc) {
    sel_mod <- "M5_Moisture_Pulse_Thermal"
    base_aicc <- m5_fit$aicc
  }
  if (!is.null(bimod_fit) && isTRUE(bimod_fit$is_bimodal_supported) && is.finite(bimod_fit$aicc) && bimod_fit$aicc + 2.0 < base_aicc) {
    sel_mod <- "M6_Bimodal_Tropical_Mixture"
  }

  orig_pred_fn <- base_fit$predict_doy_rad
  pred_fn <- function(newdata_df) {
    nd <- as.data.frame(newdata_df, check.names = FALSE, stringsAsFactors = FALSE)
    if (nrow(nd) == 0L) return(numeric(0))
    if (sel_mod == "M5_Moisture_Pulse_Thermal" && !is.null(m5_fit)) {
      nc <- compute_solar_declination_and_moisture_covariates_r(nd)
      mc <- ifelse(is.finite(nc$moisture_pulse_index), nc$moisture_pulse_index - m5_fit$mp_ref, 0.0)
      th_p <- m5_fit$mu_0 + (2.0 * pi / 365.25) * (m5_fit$b_moisture * mc)
      if (is_austral) th_p <- th_p - pi
      return(atan2(sin(th_p), cos(th_p)))
    }
    if (sel_mod == "M6_Bimodal_Tropical_Mixture" && !is.null(bimod_fit)) {
      # Predict nearest seasonal mode for each observation's calendar angle
      d_nd <- .s05_ab_extract_col(nd, c("doy"), 1.0, 366.0)
      th_nd <- 2.0 * pi * (d_nd / 365.25)
      d1 <- abs(atan2(sin(th_nd - bimod_fit$mu_1), cos(th_nd - bimod_fit$mu_1)))
      d2 <- abs(atan2(sin(th_nd - bimod_fit$mu_2), cos(th_nd - bimod_fit$mu_2)))
      return(ifelse(is.finite(th_nd), ifelse(d1 <= d2, bimod_fit$mu_1, bimod_fit$mu_2), bimod_fit$mu_1))
    }
    nd_w <- nd
    if (is_austral) {
      lc <- intersect(c("decimalLatitude", "latitude"), names(nd_w))[1L]
      if (!is.na(lc)) nd_w[[lc]] <- abs(suppressWarnings(as.numeric(nd_w[[lc]])))
    }
    th_p <- orig_pred_fn(nd_w)
    if (is_austral) th_p <- atan2(sin(th_p - pi), cos(th_p - pi))
    th_p
  }

  base_fit$selected_model <- sel_mod
  base_fit$biome_regime <- regime
  base_fit$hemisphere_unwrapped <- is_austral
  base_fit$moisture_fit <- m5_fit
  base_fit$bimodal_fit <- bimod_fit
  base_fit$predict_doy_rad <- pred_fn
  if (is_austral && is.finite(base_fit$mu_0)) {
    base_fit$mu_0 <- atan2(sin(base_fit$mu_0 - pi), cos(base_fit$mu_0 - pi))
  }
  base_fit
}
