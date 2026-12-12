if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/synthesis/triage/step07_conformal_cline_utils.R
# Modern Quantitative Systematics Engine for Stage 6A, Stage 6B, & Step 07:
#   1. Platt-calibrated OOF Mondrian Conformal Singleton Separation (Vovk et al. 2005)
#   2. Reciprocal Zapata & Jimenez (2012) Multivariate (beta, gamma) Tolerance Non-Overlap
#   3. Regime-Aware Chambers & Hillis (2020) / Cadena & Zapata (2021) Non-Clinal Step Test
#   4. OOF Ray & Lindsay (2005) / Hennig (2010) Ridgeline + Student-t Bootstrap Multimodality
#   5. Spatial-Deme-Blocked Permutation Tests (Edaphic & Circular Active-Anthesis Phenology)
# Pure POSIX ERE compliant (zero Perl escapes).
# ==============================================================================

.s07cc_with_seed <- function(seed, fn) {
  had <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  old <- if (had) get(".Random.seed", envir = .GlobalEnv, inherits = FALSE) else NULL
  on.exit({
    if (had) assign(".Random.seed", old, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  set.seed(as.integer(seed))
  fn()
}

build_15km_deme_ids_s07 <- function(df, idx = NULL) {
  n <- if (is.null(idx)) nrow(df) else length(idx)
  if (n == 0L) return(character(0))
  sub_d <- if (is.null(idx)) df else df[idx, , drop = FALSE]
  lat <- if ("decimalLatitude" %in% names(sub_d)) suppressWarnings(as.numeric(sub_d$decimalLatitude)) else rep(NA_real_, n)
  lon <- if ("decimalLongitude" %in% names(sub_d)) suppressWarnings(as.numeric(sub_d$decimalLongitude)) else rep(NA_real_, n)
  eks <- if ("exsiccatae_key" %in% names(sub_d)) trimws(as.character(sub_d$exsiccatae_key)) else rep("", n)
  eks[is.na(eks) | toupper(eks) %in% c("NA", "NAN", "NONE", "NULL")] <- ""
  cat_v <- if ("catalogNumber" %in% names(sub_d)) trimws(as.character(sub_d$catalogNumber)) else paste0("ROW_", seq_len(n))
  cat_v[is.na(cat_v) | !nzchar(cat_v)] <- paste0("ROW_", which(is.na(cat_v) | !nzchar(cat_v)))
  geo_ok <- is.finite(lat) & is.finite(lon)
  lat_step <- 0.135
  lon_step <- ifelse(geo_ok, 0.135 / pmax(0.25, cos(lat * pi / 180.0)), 0.135)
  ifelse(
    geo_ok,
    paste0("D15_", floor(lat / lat_step), "_", floor(lon / lon_step)),
    ifelse(nzchar(eks), paste0("EXS_", eks), paste0("CAT_", cat_v))
  )
}

calibrate_oof_platt_probs_r <- function(scores, y_bin, equal_priors = TRUE) {
  ok <- is.finite(scores) & !is.na(y_bin)
  s_ok <- pmax(-18.0, pmin(18.0, as.numeric(scores[ok])))
  y_ok <- as.integer(y_bin[ok])
  a_fit <- 1.0; b_fit <- 0.0
  if (length(y_ok) >= 10L && sum(y_ok == 1L) >= 3L && sum(y_ok == 0L) >= 3L && isTRUE(stats::sd(s_ok) > 1e-6)) {
    # Target smoothing per Platt (1999); equal-prior class weights prevent majority base-rate collapse on rare varieties
    n1 <- sum(y_ok == 1L); n0 <- sum(y_ok == 0L)
    if (isTRUE(equal_priors)) {
      n_eff <- min(n1, n0)
      t_pl <- ifelse(y_ok == 1L, (n_eff + 1.0) / (n_eff + 2.0), 1.0 / (n_eff + 2.0))
      w_pl <- ifelse(y_ok == 1L, 0.5 / n1, 0.5 / n0) * length(y_ok)
      fit <- suppressWarnings(tryCatch(stats::glm(t_pl ~ s_ok, family = stats::quasibinomial(), weights = w_pl), error = function(e) NULL))
    } else {
      t_pl <- ifelse(y_ok == 1L, (n1 + 1.0) / (n1 + 2.0), 1.0 / (n0 + 2.0))
      fit <- suppressWarnings(tryCatch(stats::glm(t_pl ~ s_ok, family = stats::quasibinomial()), error = function(e) NULL))
    }
    if (!is.null(fit)) {
      cf <- stats::coef(fit)
      if (length(cf) == 2L && all(is.finite(cf)) && cf[2L] > 0.05) {
        a_fit <- min(6.0, max(0.15, as.numeric(cf[2L])))
        b_fit <- min(10.0, max(-10.0, as.numeric(cf[1L])))
      }
    }
  }
  pred_fn <- function(sc_new) {
    z <- pmax(-20.0, pmin(20.0, b_fit + a_fit * pmax(-18.0, pmin(18.0, as.numeric(sc_new)))))
    1.0 / (1.0 + exp(-z))
  }
  list(a = a_fit, b = b_fit, probs_oof = pred_fn(scores), predict_fn = pred_fn)
}

compute_mondrian_conformal_separation_r <- function(prob_mat, y_true, classes = NULL, alpha = 0.10) {
  P <- as.matrix(prob_mat)
  storage.mode(P) <- "double"
  y_chr <- as.character(y_true)
  if (is.null(classes)) classes <- colnames(P)
  classes <- intersect(as.character(classes), colnames(P))
  G <- length(classes)
  if (nrow(P) == 0L || G < 2L) {
    return(list(
      global_singleton_rate = NA_real_, min_singleton_rate = NA_real_,
      singleton_by_class = stats::setNames(numeric(0), character(0)),
      q_hat = stats::setNames(numeric(0), character(0)),
      pairwise_overlap = matrix(NA_real_, 0L, 0L)
    ))
  }
  q_hat <- stats::setNames(rep(NA_real_, G), classes)
  for (g in classes) {
    ig <- which(!is.na(y_chr) & (y_chr == g) & is.finite(P[, g]))
    ng <- length(ig)
    if (ng < 3L) { q_hat[g] <- 1.0; next }
    sc_g <- sort(1.0 - pmax(0.0, pmin(1.0, P[ig, g])))
    k_ord <- as.integer(ceiling((ng + 1.0) * (1.0 - as.numeric(alpha))))
    q_hat[g] <- if (k_ord <= ng) sc_g[max(1L, k_ord)] else as.numeric(stats::quantile(sc_g, probs = 1.0 - as.numeric(alpha), type = 8L, names = FALSE))
  }
  in_set <- matrix(FALSE, nrow = nrow(P), ncol = G, dimnames = list(NULL, classes))
  for (g in classes) {
    ok_g <- is.finite(P[, g])
    in_set[ok_g, g] <- ((1.0 - P[ok_g, g]) <= (q_hat[g] + 1e-12))
  }
  set_sz <- rowSums(in_set)
  sing_by <- stats::setNames(rep(NA_real_, G), classes)
  for (g in classes) {
    ig <- which(!is.na(y_chr) & (y_chr == g) & rowSums(is.finite(P[, classes, drop = FALSE])) == G)
    if (length(ig) >= 3L) sing_by[g] <- mean(set_sz[ig] == 1L & in_set[ig, g])
  }
  pw_ov <- matrix(NA_real_, nrow = G, ncol = G, dimnames = list(classes, classes))
  for (a in seq_len(G)) {
    for (b in seq_len(G)) {
      if (a == b) { pw_ov[a, b] <- 1.0; next }
      iab <- which(!is.na(y_chr) & (y_chr %in% c(classes[a], classes[b])) & rowSums(is.finite(P[, classes, drop = FALSE])) == G)
      if (length(iab) >= 4L) pw_ov[a, b] <- mean(in_set[iab, classes[a]] & in_set[iab, classes[b]])
    }
  }
  fin_s <- sing_by[is.finite(sing_by)]
  list(
    global_singleton_rate = if (length(fin_s) > 0L) mean(fin_s) else NA_real_,
    min_singleton_rate = if (length(fin_s) == G) min(fin_s) else NA_real_,
    singleton_by_class = sing_by,
    q_hat = q_hat,
    pairwise_overlap = pw_ov
  )
}

compute_zapata_jimenez_multivar_tolerance_r <- function(X_mat, g_vec, ga, gb, beta = 0.75, gamma = 0.95) {
  Xm <- if (is.matrix(X_mat)) X_mat else matrix(as.numeric(X_mat), ncol = 1L)
  storage.mode(Xm) <- "double"
  ia <- which(!is.na(g_vec) & (g_vec == ga) & rowSums(!is.finite(Xm)) == 0L)
  ib <- which(!is.na(g_vec) & (g_vec == gb) & rowSums(!is.finite(Xm)) == 0L)
  na <- length(ia); nb <- length(ib); p <- ncol(Xm)
  if (na < max(4L, p + 2L) || nb < max(4L, p + 2L) || p < 1L) {
    return(list(tol_sep_margin = NA_real_, disjoint = FALSE, c_a = NA_real_, c_b = NA_real_))
  }
  Xa <- Xm[ia, , drop = FALSE]; Xb <- Xm[ib, , drop = FALSE]
  mu_a <- colMeans(Xa); mu_b <- colMeans(Xb); dv <- mu_a - mu_b
  tol_c2 <- function(n_g, p_d) {
    df_e <- max(1.0, as.numeric(n_g - p_d))
    chi_b <- stats::qchisq(as.numeric(beta), df = p_d)
    chi_g <- max(1e-6, stats::qchisq(1.0 - as.numeric(gamma), df = df_e))
    as.numeric(p_d) * (as.numeric(n_g - 1L) / max(1.0, as.numeric(p_d))) * (1.0 + 1.0 / as.numeric(n_g)) * (chi_b / chi_g)
  }
  c2_a <- tol_c2(na, p); c2_b <- tol_c2(nb, p)
  if (p == 1L) {
    sa <- stats::sd(Xa[, 1L]); sb <- stats::sd(Xb[, 1L])
    if (!is.finite(sa) || !is.finite(sb) || (sa + sb) <= 1e-9) {
      return(list(tol_sep_margin = NA_real_, disjoint = FALSE, c_a = sqrt(c2_a), c_b = sqrt(c2_b)))
    }
    ra <- sqrt(c2_a) * sa; rb <- sqrt(c2_b) * sb
    marg <- (abs(dv[1L]) / max(1e-9, ra + rb)) - 1.0
    return(list(tol_sep_margin = round(marg, 4), disjoint = isTRUE(marg > 0.0), c_a = round(sqrt(c2_a), 3), c_b = round(sqrt(c2_b), 3)))
  }
  reg_cov <- function(Xg) {
    S <- stats::cov(Xg); S[!is.finite(S)] <- 0.0
    lam <- min(0.40, max(0.05, as.numeric(p) / max(2.0, as.numeric(nrow(Xg)))))
    d_m <- max(mean(diag(S), na.rm = TRUE), 1e-6)
    (1.0 - lam) * (0.5 * (S + t(S))) + lam * diag(d_m, p, p)
  }
  A <- c2_a * reg_cov(Xa); B <- c2_b * reg_cov(Xb)
  psi_fn <- function(lam) {
    M <- (A / lam) + (B / (1.0 - lam))
    v <- tryCatch(solve(M, dv), error = function(e) rep(0.0, p))
    max(0.0, sum(dv * v))
  }
  opt <- tryCatch(stats::optimize(psi_fn, interval = c(0.01, 0.99), maximum = TRUE), error = function(e) list(objective = 0.0))
  marg <- sqrt(max(0.0, as.numeric(opt$objective))) - 1.0
  list(tol_sep_margin = round(marg, 4), disjoint = isTRUE(marg > 0.0), c_a = round(sqrt(c2_a), 3), c_b = round(sqrt(c2_b), 3))
}

test_regime_aware_non_clinal_step_r <- function(
  y_oof, group_bin, lat, lon, elev = NULL, bio1 = NULL, bio12 = NULL,
  deme_ids = NULL, gap_km = NA_real_, is_allopatric_barrier = NULL, n_perm = 199L, seed = 42L
) {
  y <- as.numeric(y_oof); g <- as.integer(group_bin)
  n <- length(y)
  lat_v <- as.numeric(lat); lon_v <- as.numeric(lon)
  ok <- is.finite(y) & (g %in% c(0L, 1L)) & is.finite(lat_v) & is.finite(lon_v)
  if (sum(ok & g == 0L) < 4L || sum(ok & g == 1L) < 4L || !isTRUE(stats::sd(y[ok]) > 1e-8)) {
    return(list(non_clinal_pass = TRUE, non_clinal_step_p = NA_real_, partial_lineage_eta2 = NA_real_, cline_regime = "Insufficient_Geo_Default_Pass"))
  }
  y <- y[ok]; g <- g[ok]; lat_v <- lat_v[ok]; lon_v <- lon_v[ok]
  dm <- if (!is.null(deme_ids) && length(deme_ids) == n) as.character(deme_ids[ok]) else paste0("R_", seq_along(y))
  n_dm_0 <- length(unique(dm[g == 0L])); n_dm_1 <- length(unique(dm[g == 1L]))
  if (n_dm_0 < 2L || n_dm_1 < 2L || (stats::sd(lat_v) + stats::sd(lon_v)) <= 1e-6) {
    return(list(non_clinal_pass = TRUE, non_clinal_step_p = NA_real_, partial_lineage_eta2 = NA_real_, cline_regime = "Single_Deme_Default_Pass"))
  }
  if (!is.finite(gap_km)) {
    i0 <- which(g == 0L); i1 <- which(g == 1L); rad <- pi / 180.0
    dl <- outer(lat_v[i0] * rad, lat_v[i1] * rad, "-"); dn <- outer(lon_v[i0] * rad, lon_v[i1] * rad, "-")
    ah <- sin(dl / 2)^2 + outer(cos(lat_v[i0] * rad), cos(lat_v[i1] * rad), "*") * sin(dn / 2)^2
    gap_km <- min(6371.0 * 2.0 * asin(pmin(1.0, sqrt(pmax(0.0, ah)))))
  }
  sc_safe <- function(v) {
    if (is.null(v) || length(v) != n) return(NULL)
    vs <- as.numeric(v[ok]); if (mean(is.finite(vs)) < 0.60) return(NULL)
    med <- stats::median(vs[is.finite(vs)]); vs[!is.finite(vs)] <- med
    sdv <- stats::sd(vs); if (!is.finite(sdv) || sdv <= 1e-6) return(NULL)
    (vs - mean(vs)) / sdv
  }
  z_lat <- sc_safe(lat); z_lon <- sc_safe(lon)
  z_el <- sc_safe(elev); z_b1 <- sc_safe(bio1); z_b12 <- sc_safe(bio12)
  lin_list <- Filter(Negate(is.null), list(lat = z_lat, lon = z_lon, elev = z_el, bio1 = z_b1, bio12 = z_b12))
  if (length(lin_list) == 0L) {
    return(list(non_clinal_pass = TRUE, non_clinal_step_p = NA_real_, partial_lineage_eta2 = NA_real_, cline_regime = "No_Env_Gradient"))
  }
  Z_lin <- do.call(cbind, lin_list)
  u_dm <- unique(dm); dm_idx <- match(dm, u_dm)
  raw_diff <- mean(y[g == 1L]) - mean(y[g == 0L])
  raw_sign <- if (raw_diff >= 0.0) 1.0 else -1.0
  raw_step <- abs(raw_diff)

  use_allopatric_reg <- if (!is.null(is_allopatric_barrier) && !is.na(is_allopatric_barrier)) isTRUE(as.logical(is_allopatric_barrier)) else (is.finite(gap_km) && gap_km >= 150.0)
  if (!use_allopatric_reg) {
    # Regime A (Contiguous / Parapatric): Spatial polynomial + macroclimate partial ANCOVA with Freedman-Lane deme permutation
    # Cap localized small-N minority endemics (< 40 sheets or < 15 demes) to linear covariates so a quadratic surface does not absorb genuine enclave signal
    Z_use <- Z_lin
    n_min_grp <- min(sum(g == 0L), sum(g == 1L)); n_min_dm <- min(n_dm_0, n_dm_1)
    if (!is.null(z_lat) && !is.null(z_lon) && length(u_dm) >= 15L && n_min_grp >= 40L && n_min_dm >= 15L) {
      Z_q <- cbind(lat2 = z_lat^2 - mean(z_lat^2), lon2 = z_lon^2 - mean(z_lon^2), latlon = z_lat * z_lon)
      if (ncol(Z_lin) + ncol(Z_q) <= max(2L, floor(length(u_dm) / 2.5))) Z_use <- cbind(Z_lin, Z_q)
    }
    X0 <- cbind(1.0, Z_use); X1 <- cbind(1.0, g, Z_use)
    qr0 <- qr(X0); qr1 <- qr(X1)
    coef_g <- qr.coef(qr1, y)[2L]
    if (!is.finite(coef_g) || (coef_g * raw_sign) <= 0.0) {
      return(list(non_clinal_pass = FALSE, non_clinal_step_p = 1.0, partial_lineage_eta2 = 0.0, cline_regime = "Parapatric_Spline_Climate_ANCOVA"))
    }
    y_hat0 <- as.numeric(qr.fitted(qr0, y)); e0 <- y - y_hat0
    rss0 <- sum(e0^2); rss1 <- sum(qr.resid(qr1, y)^2)
    ss_g <- max(0.0, rss0 - rss1)
    pi_g <- mean(g == 1L)
    ss_g_bal <- ss_g * (0.25 / max(1e-6, pi_g * (1.0 - pi_g)))
    eta2_p <- ss_g_bal / max(1e-12, ss_g_bal + rss1)
    f_obs <- ss_g / max(1e-12, rss1 / max(1.0, length(y) - qr1$rank))
    dm_e0 <- tapply(e0, dm, mean)
    dm_e_res <- e0 - as.numeric(dm_e0[dm])
    n_p <- as.integer(n_perm)
    ge_cnt <- .s07cc_with_seed(seed, function() {
      cnt <- 0L
      for (b in seq_len(n_p)) {
        perm_dm <- unname(dm_e0[sample.int(length(u_dm))])
        yb <- y_hat0 + perm_dm[dm_idx] + dm_e_res
        r0b <- sum(qr.resid(qr0, yb)^2); r1b <- sum(qr.resid(qr1, yb)^2)
        fb <- max(0.0, r0b - r1b) / max(1e-12, r1b / max(1.0, length(y) - qr1$rank))
        if (is.finite(fb) && fb >= (f_obs - 1e-12)) cnt <- cnt + 1L
      }
      cnt
    })
    p_val <- (1.0 + as.numeric(ge_cnt)) / (as.numeric(n_p) + 1.0)
    return(list(
      non_clinal_pass = isTRUE(p_val < 0.05 && eta2_p >= 0.08),
      non_clinal_step_p = round(p_val, 4),
      partial_lineage_eta2 = round(eta2_p, 4),
      cline_regime = "Parapatric_Spline_Climate_ANCOVA"
    ))
  }

  # Regime B (Wide Allopatric Disjunction >= 150 km; Cadena & Zapata 2021):
  # Project (lat, lon) onto the 1D inter-lineage centroid axis to prevent collinear (lat, lon) cancellation,
  # estimate ridge-stabilized pooled within-lineage gradient beta_within, and test same-direction excess step
  cos_m <- cos(mean(lat_v) * pi / 180.0)
  dx_c <- (mean(lon_v[g == 1L]) - mean(lon_v[g == 0L])) * cos_m; dy_c <- mean(lat_v[g == 1L]) - mean(lat_v[g == 0L])
  nrm_c <- sqrt(dx_c^2 + dy_c^2)
  s_geo <- if (is.finite(nrm_c) && nrm_c > 1e-8) {
    v_sg <- ((lon_v - mean(lon_v)) * cos_m * dx_c + (lat_v - mean(lat_v)) * dy_c) / nrm_c
    sd_sg <- stats::sd(v_sg); if (is.finite(sd_sg) && sd_sg > 1e-6) (v_sg - mean(v_sg)) / sd_sg else NULL
  } else NULL
  Z_b <- do.call(cbind, Filter(Negate(is.null), list(s_geo = s_geo, elev = z_el, bio1 = z_b1, bio12 = z_b12)))
  if (is.null(Z_b) || ncol(Z_b) == 0L) Z_b <- Z_lin
  Z_w <- Z_b; y_w <- y
  for (gv in c(0L, 1L)) { ig <- which(g == gv); y_w[ig] <- y[ig] - mean(y[ig]); Z_w[ig, ] <- sweep(Z_b[ig, , drop = FALSE], 2L, colMeans(Z_b[ig, , drop = FALSE]), "-") }
  p_b <- ncol(Z_w); lam_b <- if (p_b >= 2L) 0.05 * length(y_w) else 1e-6
  b_within <- tryCatch(as.numeric(solve(crossprod(Z_w) + diag(lam_b, p_b, p_b), crossprod(Z_w, y_w))), error = function(e) rep(0.0, p_b))
  b_within[!is.finite(b_within)] <- 0.0
  y_adj <- y - as.numeric(Z_b %*% b_within)
  dm_y <- as.numeric(tapply(y_adj, dm, mean))
  dm_g <- as.integer(tapply(g, dm, function(v) as.integer(mean(v) >= 0.5)))
  step_signed <- raw_sign * (mean(dm_y[dm_g == 1L]) - mean(dm_y[dm_g == 0L]))
  if (!is.finite(step_signed) || step_signed <= 0.0) {
    return(list(non_clinal_pass = FALSE, non_clinal_step_p = 1.0, partial_lineage_eta2 = 0.0, cline_regime = "Allopatric_Within_Slope_Extrapolation"))
  }
  ss_tot <- sum((dm_y - mean(dm_y))^2)
  ss_res <- sum((dm_y[dm_g == 0L] - mean(dm_y[dm_g == 0L]))^2) + sum((dm_y[dm_g == 1L] - mean(dm_y[dm_g == 1L]))^2)
  eta2_adj <- max(0.0, (ss_tot - ss_res) / max(1e-12, ss_tot))
  n1_d <- sum(dm_g == 1L); n_d <- length(dm_g); n_p <- as.integer(n_perm)
  ge_cnt <- .s07cc_with_seed(seed, function() {
    cnt <- 0L
    for (b in seq_len(n_p)) {
      sel <- sample.int(n_d, size = n1_d, replace = FALSE)
      sb <- raw_sign * (mean(dm_y[sel]) - mean(dm_y[-sel]))
      if (is.finite(sb) && sb >= (step_signed - 1e-12)) cnt <- cnt + 1L
    }
    cnt
  })
  p_val <- (1.0 + as.numeric(ge_cnt)) / (as.numeric(n_p) + 1.0)
  pass_b <- isTRUE(p_val < 0.05 && (step_signed >= 0.35 * max(raw_step, 1e-6) || eta2_adj >= 0.12))
  list(
    non_clinal_pass = pass_b,
    non_clinal_step_p = round(p_val, 4),
    partial_lineage_eta2 = round(eta2_adj, 4),
    cline_regime = "Allopatric_Within_Slope_Extrapolation"
  )
}

test_oof_ridgeline_multimodality_r <- function(scores_sym, n_boot = 99L, seed = 42L) {
  s <- as.numeric(scores_sym[is.finite(scores_sym)])
  if (length(s) < 14L || !isTRUE(stats::sd(s) >= 1e-4)) {
    return(list(bimodal_isolated = FALSE, tau_saddle = 1.0, boot_lrt_p = 1.0, delta_bic = NA_real_, intermed_frac = NA_real_))
  }
  probs_sym <- 1.0 / (1.0 + exp(-pmax(-20.0, pmin(20.0, s))))
  intermed_f <- mean(probs_sym > 0.30 & probs_sym < 0.70)
  if (!requireNamespace("mclust", quietly = TRUE)) {
    return(list(bimodal_isolated = FALSE, tau_saddle = 1.0, boot_lrt_p = 1.0, delta_bic = NA_real_, intermed_frac = round(intermed_f, 4)))
  }
  mc1 <- tryCatch(mclust::Mclust(s, G = 1L, verbose = FALSE), error = function(e) NULL)
  mc2 <- tryCatch(mclust::Mclust(s, G = 2L, modelNames = c("E", "V"), verbose = FALSE), error = function(e) NULL)
  if (is.null(mc1) || is.null(mc2) || !is.finite(mc1$loglik) || !is.finite(mc2$loglik)) {
    return(list(bimodal_isolated = FALSE, tau_saddle = 1.0, boot_lrt_p = 1.0, delta_bic = NA_real_, intermed_frac = round(intermed_f, 4)))
  }
  mus <- as.numeric(mc2$parameters$mean)
  pros <- as.numeric(mc2$parameters$pro)
  vars <- as.numeric(mc2$parameters$variance$sigmasq)
  if (length(vars) == 1L) vars <- rep(vars, 2L)
  sds <- sqrt(pmax(1e-8, vars))
  ord <- order(mus); mus <- mus[ord]; pros <- pros[ord]; sds <- sds[ord]
  grid_x <- seq(mus[1L], mus[2L], length.out = 200L)
  dens_g <- pros[1L] * stats::dnorm(grid_x, mus[1L], sds[1L]) + pros[2L] * stats::dnorm(grid_x, mus[2L], sds[2L])
  pk_lo <- min(dens_g[1L], dens_g[length(dens_g)])
  tau_sad <- if (is.finite(pk_lo) && pk_lo > 1e-12) min(dens_g) / pk_lo else 1.0
  lrt_obs <- max(0.0, 2.0 * (as.numeric(mc2$loglik) - as.numeric(mc1$loglik)))
  delta_bic <- as.numeric(mc2$bic - mc1$bic)
  boot_p <- 1.0
  if (is.finite(tau_sad) && tau_sad < 0.80 && is.finite(delta_bic) && delta_bic >= 4.0) {
    mu_r <- stats::median(s); sc_r <- max(1.4826 * stats::mad(s, constant = 1.0), stats::sd(s), 1e-4)
    n_s <- length(s); nb <- as.integer(n_boot)
    ge_b <- .s07cc_with_seed(seed, function() {
      cnt <- 0L
      for (b in seq_len(nb)) {
        sb <- mu_r + sc_r * (stats::rt(n_s, df = 5.0) / sqrt(5.0 / 3.0))
        b1 <- tryCatch(mclust::Mclust(sb, G = 1L, verbose = FALSE), error = function(e) NULL)
        b2 <- tryCatch(mclust::Mclust(sb, G = 2L, modelNames = c("E", "V"), verbose = FALSE), error = function(e) NULL)
        if (!is.null(b1) && !is.null(b2) && is.finite(b1$loglik) && is.finite(b2$loglik)) {
          if (2.0 * (b2$loglik - b1$loglik) >= (lrt_obs - 1e-12)) cnt <- cnt + 1L
        }
      }
      cnt
    })
    boot_p <- (1.0 + as.numeric(ge_b)) / (as.numeric(nb) + 1.0)
  }
  bimod_ok <- is.finite(tau_sad) && (tau_sad < 0.80) && is.finite(boot_p) && (boot_p < 0.05) && (intermed_f <= 0.22)
  list(
    bimodal_isolated = isTRUE(bimod_ok), tau_saddle = round(tau_sad, 4),
    boot_lrt_p = round(boot_p, 4), delta_bic = round(delta_bic, 2),
    intermed_frac = round(intermed_f, 4)
  )
}

deme_blocked_perm_test_2group_r <- function(vals, grp_bin, deme_ids, is_circular = FALSE, n_perm = 199L, seed = 42L) {
  v <- as.numeric(vals); g <- as.integer(grp_bin)
  dm <- as.character(deme_ids)
  ok <- is.finite(v) & (g %in% c(0L, 1L)) & !is.na(dm) & nzchar(dm)
  if (sum(ok & g == 0L) < 3L || sum(ok & g == 1L) < 3L) return(NA_real_)
  v <- v[ok]; g <- g[ok]; dm <- dm[ok]
  key_dg <- paste0(g, "||", dm)
  u_keys <- unique(key_dg)
  dm_g <- as.integer(sub("\\|\\|.*$", "", u_keys))
  if (sum(dm_g == 0L) < 3L || sum(dm_g == 1L) < 3L) return(NA_real_)
  if (isTRUE(is_circular)) {
    th <- 2.0 * pi * (v / 365.25)
    dm_th <- vapply(u_keys, function(k) {
      ik <- which(key_dg == k)
      atan2(mean(sin(th[ik])), mean(cos(th[ik])))
    }, numeric(1L))
    calc_st <- function(sel) {
      t1 <- atan2(mean(sin(dm_th[sel])), mean(cos(dm_th[sel])))
      t0 <- atan2(mean(sin(dm_th[-sel])), mean(cos(dm_th[-sel])))
      abs(atan2(sin(t1 - t0), cos(t1 - t0)))
    }
  } else {
    dm_v <- vapply(u_keys, function(k) stats::median(v[key_dg == k]), numeric(1L))
    calc_st <- function(sel) abs(mean(dm_v[sel]) - mean(dm_v[-sel]))
  }
  obs <- calc_st(which(dm_g == 1L))
  if (!is.finite(obs)) return(NA_real_)
  n1 <- sum(dm_g == 1L); n_u <- length(dm_g); np <- as.integer(n_perm)
  ge <- .s07cc_with_seed(seed, function() {
    cnt <- 0L
    for (b in seq_len(np)) {
      sb <- calc_st(sample.int(n_u, size = n1, replace = FALSE))
      if (is.finite(sb) && sb >= (obs - 1e-12)) cnt <- cnt + 1L
    }
    cnt
  })
  (1.0 + as.numeric(ge)) / (as.numeric(np) + 1.0)
}

evaluate_stage06_pairwise_conformal_cline_r <- function(df, tr_idx, lineage_vec, valid_lin, oof_mat_tr, mdl_full, X_all_s, lat_v, lon_v, blk_v, seed = 42L) {
  G <- length(valid_lin)
  conf_res <- compute_mondrian_conformal_separation_r(oof_mat_tr, lineage_vec[tr_idx], classes = valid_lin, alpha = 0.10)
  conf_res_a20 <- compute_mondrian_conformal_separation_r(oof_mat_tr, lineage_vec[tr_idx], classes = valid_lin, alpha = 0.20)
  dm_tr <- build_15km_deme_ids_s07(df, tr_idx)
  el_tr <- if ("elevation_m" %in% names(df)) suppressWarnings(as.numeric(df$elevation_m[tr_idx])) else NULL
  b1_tr <- if ("bio1_temp_mean" %in% names(df)) suppressWarnings(as.numeric(df$bio1_temp_mean[tr_idx])) else if ("bio1" %in% names(df)) suppressWarnings(as.numeric(df$bio1[tr_idx])) else NULL
  b12_tr <- if ("bio12_precip_annual" %in% names(df)) suppressWarnings(as.numeric(df$bio12_precip_annual[tr_idx])) else if ("bio12" %in% names(df)) suppressWarnings(as.numeric(df$bio12[tr_idx])) else NULL
  focal_sp_cl <- if ("species_standardized" %in% names(df)) {
    sp_c <- trimws(as.character(df$species_standardized)); sp_c <- sp_c[!is.na(sp_c) & nzchar(sp_c)]
    if (length(sp_c) > 0L) names(sort(table(sp_c), decreasing = TRUE))[1L] else ""
  } else ""
  pair_rows <- list()
  for (pr in utils::combn(valid_lin, 2L, simplify = FALSE)) {
    ga <- pr[1L]; gb <- pr[2L]
    loc_a <- which(lineage_vec[tr_idx] == ga); loc_b <- which(lineage_vec[tr_idx] == gb)
    ia <- tr_idx[loc_a]; ib <- tr_idx[loc_b]
    diff_mu <- mdl_full$mu[ga, ] - mdl_full$mu[gb, ]
    d2_raw <- max(0.0, as.numeric(t(diff_mu) %*% mdl_full$Sigma_inv %*% diff_mu))
    d2_bc <- max(0.0, d2_raw - ncol(X_all_s) * (1.0 / max(2L, length(ia)) + 1.0 / max(2L, length(ib))))
    pw_oof <- 0.5 * (mean(oof_mat_tr[loc_a, ga] >= oof_mat_tr[loc_a, gb], na.rm = TRUE) + mean(oof_mat_tr[loc_b, gb] > oof_mat_tr[loc_b, ga], na.rm = TRUE))
    loc_ab <- c(loc_a, loc_b); g_ab <- c(rep(ga, length(loc_a)), rep(gb, length(loc_b)))
    z_ab <- log(pmax(1e-6, oof_mat_tr[loc_ab, ga]) / pmax(1e-6, oof_mat_tr[loc_ab, gb]))
    z_a <- z_ab[seq_along(loc_a)]; z_b <- z_ab[length(loc_a) + seq_along(loc_b)]
    z_a <- z_a[is.finite(z_a)]; z_b <- z_b[is.finite(z_b)]
    iqr_sep <- if (length(z_a) >= 4L && length(z_b) >= 4L) {
      qa <- stats::quantile(z_a, c(0.25, 0.75), na.rm = TRUE); qb <- stats::quantile(z_b, c(0.25, 0.75), na.rm = TRUE)
      isTRUE(qa[1L] > qb[2L] || qb[1L] > qa[2L])
    } else FALSE
    zj50 <- compute_zapata_jimenez_multivar_tolerance_r(z_ab, g_ab, ga, gb, beta = 0.50, gamma = 0.95)
    zj75 <- compute_zapata_jimenez_multivar_tolerance_r(z_ab, g_ab, ga, gb, beta = 0.75, gamma = 0.95)
    zj85 <- compute_zapata_jimenez_multivar_tolerance_r(z_ab, g_ab, ga, gb, beta = 0.85, gamma = 0.95)
    dm_p <- deme_blocked_perm_test_2group_r(z_ab, as.integer(g_ab == gb), dm_tr[loc_ab], is_circular = FALSE, n_perm = 199L, seed = seed)
    allo_ab <- if (exists("evaluate_biological_allopatry_barrier_r", mode = "function")) {
      tryCatch(evaluate_biological_allopatry_barrier_r(cbind(lon_v[ia], lat_v[ia]), cbind(lon_v[ib], lat_v[ib]), focal_taxon = focal_sp_cl, env_a = df[ia, , drop = FALSE], env_b = df[ib, , drop = FALSE]), error = function(e) NULL)
    } else NULL
    cl_r <- test_regime_aware_non_clinal_step_r(z_ab, as.integer(g_ab == gb), lat_v[tr_idx[loc_ab]], lon_v[tr_idx[loc_ab]], elev = if (!is.null(el_tr)) el_tr[loc_ab] else NULL, bio1 = if (!is.null(b1_tr)) b1_tr[loc_ab] else NULL, bio12 = if (!is.null(b12_tr)) b12_tr[loc_ab] else NULL, deme_ids = dm_tr[loc_ab], n_perm = 199L, seed = seed, is_allopatric_barrier = if (!is.null(allo_ab)) isTRUE(allo_ab$is_verified_biological_allopatry) else NULL)
    pw_conf <- if (ga %in% rownames(conf_res$pairwise_overlap) && gb %in% colnames(conf_res$pairwise_overlap) && is.finite(conf_res$pairwise_overlap[ga, gb])) round(1.0 - conf_res$pairwise_overlap[ga, gb], 4) else NA_real_
    pw_conf_a20 <- if (ga %in% rownames(conf_res_a20$pairwise_overlap) && gb %in% colnames(conf_res_a20$pairwise_overlap) && is.finite(conf_res_a20$pairwise_overlap[ga, gb])) round(1.0 - conf_res_a20$pairwise_overlap[ga, gb], 4) else NA_real_
    pair_rows[[length(pair_rows) + 1L]] <- data.frame(
      lineage_a = ga, lineage_b = gb, n_a = length(ia), n_b = length(ib),
      mahalanobis_d = round(sqrt(d2_bc), 3), pairwise_oof_acc = round(pw_oof, 4),
      conformal_singleton_sep_rate = pw_conf, conformal_singleton_sep_rate_a20 = pw_conf_a20, iqr_non_overlap = isTRUE(iqr_sep),
      zj_tol_sep_50 = zj50$tol_sep_margin, zj_multivar_tol_sep = zj75$tol_sep_margin, zj_tol_sep_85 = zj85$tol_sep_margin,
      morph_deme_perm_p = if (is.finite(dm_p)) round(dm_p, 4) else NA_real_,
      non_clinal_step_p = cl_r$non_clinal_step_p, partial_lineage_eta2 = cl_r$partial_lineage_eta2,
      non_clinal_pass = isTRUE(cl_r$non_clinal_pass), cline_regime = cl_r$cline_regime,
      stringsAsFactors = FALSE
    )
  }
  list(conf_res = conf_res, conf_res_a20 = conf_res_a20, pair_df = do.call(rbind, pair_rows))
}

extract_lineage_conformal_gate_metrics_r <- function(g, ss_lin, oof_res, pw_sub, above_chance_morph) {
  rec_g <- if (g %in% names(oof_res$recall_by_lin)) as.numeric(oof_res$recall_by_lin[g]) else NA_real_
  sing_g <- if (!is.null(oof_res$conformal_singleton_by_lin) && (g %in% names(oof_res$conformal_singleton_by_lin))) as.numeric(oof_res$conformal_singleton_by_lin[g]) else rec_g
  sing_a20 <- if (!is.null(oof_res$conformal_singleton_by_lin_a20) && (g %in% names(oof_res$conformal_singleton_by_lin_a20))) as.numeric(oof_res$conformal_singleton_by_lin_a20[g]) else sing_g
  pw_vs_ss <- if (nrow(pw_sub) > 0L && nzchar(ss_lin) && g != ss_lin) pw_sub[pw_sub$lineage_a == ss_lin | pw_sub$lineage_b == ss_lin, , drop = FALSE] else pw_sub
  pw_use <- if (nrow(pw_vs_ss) > 0L) pw_vs_ss else pw_sub
  get_min <- function(col) if (nrow(pw_use) > 0L && col %in% names(pw_use) && any(is.finite(pw_use[[col]]))) min(pw_use[[col]], na.rm = TRUE) else NA_real_
  get_max <- function(col) if (nrow(pw_use) > 0L && col %in% names(pw_use) && any(is.finite(pw_use[[col]]))) max(pw_use[[col]], na.rm = TRUE) else NA_real_
  zj50 <- get_min("zj_tol_sep_50"); zj75 <- get_min("zj_multivar_tol_sep"); zj85 <- get_min("zj_tol_sep_85")
  dm_p <- get_max("morph_deme_perm_p"); cl_p <- get_max("non_clinal_step_p"); cl_e <- get_min("partial_lineage_eta2")
  cl_ok <- if (nrow(pw_use) > 0L && "non_clinal_pass" %in% names(pw_use)) all(pw_use$non_clinal_pass %in% TRUE) else TRUE
  dm_ok <- !is.finite(dm_p) || (dm_p < 0.05)
  p_var <- isTRUE(above_chance_morph && dm_ok && cl_ok && ((is.finite(sing_a20) && sing_a20 >= 0.60) || (is.finite(zj50) && zj50 > 0.0 && is.finite(sing_a20) && sing_a20 >= 0.50)))
  p_sp <- isTRUE(above_chance_morph && dm_ok && cl_ok && ((is.finite(sing_g) && sing_g >= 0.85) || (is.finite(zj75) && zj75 > 0.0 && is.finite(sing_g) && sing_g >= 0.70)))
  list(rec_g = rec_g, sing_g = sing_g, sing_a20 = sing_a20, zj50 = zj50, zj75 = zj75, zj85 = zj85, dm_p = dm_p, cl_p = cl_p, cl_e = cl_e, cl_ok = cl_ok, pass_var = p_var, pass_sp = p_sp)
}
