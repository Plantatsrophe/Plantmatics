#!/usr/bin/env Rscript
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/ecology/niche_and_sdm/step05_nunes_pearson_null.R
# Project: Plantmatics Species Delimitation & Morphometrics Pipeline (NCU)
# Description:
#   Nunes & Pearson (2017) Biogeographic Null Model for Ecological Niche
#   Divergence (Random Geographic Range-Bisection Null + Accessible-M Rigid-Body
#   Rotation/Translation Null + Spatially Autocorrelated Linear-Trend GP Null
#   for post-selection exploratory partitions) plus Adjusted Rand Index (ARI).
#   1-vs-N bit-exact parallel execution via plantmatics_par_lapply(). Pure POSIX ERE.
# ==============================================================================

compute_adjusted_rand_index_r <- function(a, b) {
  a_c <- as.character(a); b_c <- as.character(b)
  ok <- !is.na(a_c) & nzchar(trimws(a_c)) & !is.na(b_c) & nzchar(trimws(b_c))
  if (sum(ok) < 2L) return(NA_real_)
  tab <- table(a_c[ok], b_c[ok])
  n <- sum(tab)
  if (n < 2L) return(NA_real_)
  c2 <- function(x) sum(x * (x - 1.0) * 0.5)
  sum_ij <- c2(as.numeric(tab))
  sum_i <- c2(as.numeric(rowSums(tab)))
  sum_j <- c2(as.numeric(colSums(tab)))
  tot_c <- n * (n - 1.0) * 0.5
  if (tot_c <= 0.0) return(NA_real_)
  exp_idx <- (sum_i * sum_j) / tot_c
  max_idx <- 0.5 * (sum_i + sum_j)
  den <- max_idx - exp_idx
  if (!is.finite(den) || abs(den) < 1e-12) return(if (abs(sum_ij - exp_idx) < 1e-12) 1.0 else 0.0)
  round(max(-1.0, min(1.0, (sum_ij - exp_idx) / den)), 4)
}

.np_rng_exec <- function(seed, expr) {
  if (exists("with_preserved_rng_seed_r", mode = "function")) return(with_preserved_rng_seed_r(as.integer(seed), expr))
  had_s <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  old_s <- if (had_s) get(".Random.seed", envir = .GlobalEnv, inherits = FALSE) else NULL
  on.exit({
    if (had_s) assign(".Random.seed", old_s, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  set.seed(as.integer(seed))
  force(expr)
}

.np_project_xy_km <- function(coords_geo) {
  if (exists(".s05_project_xy_km", mode = "function")) return(.s05_project_xy_km(coords_geo))
  lon <- suppressWarnings(as.numeric(coords_geo[, 1L]))
  lat <- suppressWarnings(as.numeric(coords_geo[, 2L]))
  lat0 <- stats::median(lat[is.finite(lat)], na.rm = TRUE)
  if (!is.finite(lat0)) lat0 <- 35.0
  cbind(x_km = lon * 111.32 * max(0.20, cos(lat0 * pi / 180.0)), y_km = lat * 111.32)
}

.np_deme_weights <- function(xy_km, deme_km = 10.0) {
  tol <- max(1.0, as.numeric(deme_km))
  dk <- paste0(floor(xy_km[, 1L] / tol), "_", floor(xy_km[, 2L] / tol))
  tb <- table(dk)
  1.0 / pmax(1.0, as.numeric(tb[dk]))
}

compute_deme_weighted_mahal_sep_r <- function(X, grp, coords_geo, deme_km = 10.0) {
  X <- as.matrix(X); storage.mode(X) <- "double"
  g <- as.character(grp)
  ok <- !is.na(g) & nzchar(trimws(g)) & rowSums(!is.finite(X)) == 0L
  if (sum(ok) < 6L) return(0.0)
  Xo <- X[ok, , drop = FALSE]; go <- g[ok]
  xy <- .np_project_xy_km(coords_geo[ok, , drop = FALSE])
  w <- .np_deme_weights(xy, deme_km = deme_km)
  ug <- sort(unique(go)); K <- length(ug); d <- ncol(Xo)
  if (K < 2L || d < 1L) return(0.0)

  mus <- matrix(0.0, nrow = K, ncol = d)
  Sw <- matrix(0.0, nrow = d, ncol = d)
  tot_w <- 0.0
  for (k in seq_len(K)) {
    ik <- which(go == ug[k])
    if (length(ik) < 2L) return(0.0)
    wk <- w[ik]; swk <- sum(wk)
    if (!is.finite(swk) || swk <= 1e-12) return(0.0)
    muk <- as.numeric(colSums(Xo[ik, , drop = FALSE] * wk) / swk)
    mus[k, ] <- muk
    R <- sweep(Xo[ik, , drop = FALSE], 2L, muk, "-")
    Sw <- Sw + crossprod(R * sqrt(wk))
    tot_w <- tot_w + swk
  }
  Sw <- Sw / max(1.0, tot_w - as.numeric(K))
  Sw[!is.finite(Sw)] <- 0.0
  Sw <- 0.5 * (Sw + t(Sw))
  tr_mean <- max(1e-4, mean(pmax(diag(Sw), 1e-4)))
  S_reg <- 0.85 * Sw + 0.15 * diag(tr_mean, d, d)
  Si <- tryCatch(solve(S_reg), error = function(e) diag(1.0 / tr_mean, d, d))

  min_d <- Inf
  for (a in seq_len(K - 1L)) {
    for (b in seq.int(a + 1L, K)) {
      dv <- mus[a, ] - mus[b, ]
      dab <- sqrt(max(0.0, as.numeric(crossprod(dv, Si %*% dv))))
      if (is.finite(dab) && dab < min_d) min_d <- dab
    }
  }
  if (is.finite(min_d)) min_d else 0.0
}

.np_min_intergroup_gap_km <- function(xy_km, grp) {
  ug <- sort(unique(grp))
  if (length(ug) < 2L) return(0.0)
  min_g <- Inf
  for (a in seq_len(length(ug) - 1L)) {
    xa <- xy_km[grp == ug[a], , drop = FALSE]
    for (b in seq.int(a + 1L, length(ug))) {
      xb <- xy_km[grp == ug[b], , drop = FALSE]
      # Sample up to 150 points per group for fast exact-scale gap check
      if (nrow(xa) > 150L) xa <- xa[seq.int(1L, nrow(xa), length.out = 150L), , drop = FALSE]
      if (nrow(xb) > 150L) xb <- xb[seq.int(1L, nrow(xb), length.out = 150L), , drop = FALSE]
      d2 <- outer(xa[, 1L], xb[, 1L], "-")^2 + outer(xa[, 2L], xb[, 2L], "-")^2
      gab <- sqrt(max(0.0, min(d2, na.rm = TRUE)))
      if (is.finite(gab) && gab < min_g) min_g <- gab
    }
  }
  if (is.finite(min_g)) min_g else 0.0
}

.np_random_spatial_bisection_labels <- function(xy_km, props) {
  n <- nrow(xy_km); K <- length(props)
  if (K < 2L || n < K) return(rep("G1", n))
  theta <- stats::runif(1L, 0.0, pi)
  proj <- xy_km[, 1L] * cos(theta) + xy_km[, 2L] * sin(theta) + stats::rnorm(n, 0.0, 1e-6)
  ord <- order(proj)
  cnts <- pmax(2L, as.integer(round(props * n)))
  cnts[K] <- max(2L, n - sum(cnts[-K]))
  while (sum(cnts) > n && any(cnts > 2L)) {
    im <- which.max(cnts); cnts[im] <- cnts[im] - 1L
  }
  while (sum(cnts) < n) {
    im <- which.min(cnts); cnts[im] <- cnts[im] + 1L
  }
  lbl <- character(n)
  pos <- 1L
  for (k in seq_len(K)) {
    end_p <- min(n, pos + cnts[k] - 1L)
    if (pos <= end_p) lbl[ord[pos:end_p]] <- paste0("G", k)
    pos <- end_p + 1L
  }
  lbl[!nzchar(lbl)] <- paste0("G", K)
  lbl
}

.np_fit_unimodal_spatial_gp_null_params <- function(Xo, xy_km) {
  n <- nrow(Xo); d <- ncol(Xo)
  # Stationary zero-mean spatially autocorrelated unimodal GP calibrated to total covariance cov(Xo)
  # (never fits X ~ lat + lon, which would memorize abrupt allopatric/Fall-Line step jumps into the null!)
  S_tot <- stats::cov(Xo)
  S_tot[!is.finite(S_tot)] <- 0.0
  S_tot <- 0.5 * (S_tot + t(S_tot))
  S_tot <- 0.90 * S_tot + 0.10 * diag(pmax(diag(S_tot), 1e-4), d, d)
  eg_c <- eigen(S_tot, symmetric = TRUE)
  L_c <- eg_c$vectors %*% diag(sqrt(pmax(eg_c$values, 1e-6)), d, d)

  dk <- paste0(floor(xy_km[, 1L] / 10.0), "_", floor(xy_km[, 2L] / 10.0))
  u_dk <- unique(dk); d_map <- match(dk, u_dk)
  if (length(u_dk) <= 200L) {
    d_xy <- cbind(as.numeric(tapply(xy_km[, 1L], d_map, mean)), as.numeric(tapply(xy_km[, 2L], d_map, mean)))
  } else {
    km_d <- .np_rng_exec(42L, stats::kmeans(xy_km, centers = 180L, iter.max = 30L, nstart = 5L))
    d_map <- as.integer(km_d$cluster); d_xy <- km_d$centers
  }
  m_d <- nrow(d_xy); D_km <- as.matrix(stats::dist(d_xy))
  r_km <- max(20.0, min(350.0, 0.35 * stats::median(D_km[upper.tri(D_km)], na.rm = TRUE)))
  if (!is.finite(r_km)) r_km <- 60.0
  C_sp <- 0.25 * diag(1.0, m_d) + 0.75 * exp(-D_km / r_km)
  eg_s <- eigen(C_sp, symmetric = TRUE)
  L_sp <- eg_s$vectors %*% diag(sqrt(pmax(eg_s$values, 1e-6)), m_d, m_d)
  list(L_c = L_c, L_sp = L_sp, d_map = d_map, n = n, d = d)
}

.np_draw_unimodal_gp_matrix <- function(gp) {
  Z_d <- (gp$L_sp %*% matrix(stats::rnorm(nrow(gp$L_sp) * gp$d), nrow(gp$L_sp), gp$d))[gp$d_map, , drop = FALSE]
  Z_n <- matrix(stats::rnorm(gp$n * gp$d), gp$n, gp$d)
  t_sc <- sqrt(12.0 / pmax(stats::rchisq(gp$n, df = 12.0), 1.0))
  sweep((sqrt(0.65) * Z_d + sqrt(0.35) * Z_n) %*% t(gp$L_c), 1L, t_sc, "*")
}

.np_draw_rigid_body_m_matrix <- function(xy_km, xy_m, X_m_z) {
  n <- nrow(xy_km); nm <- nrow(xy_m)
  ctr_o <- colMeans(xy_km)
  xy_c <- sweep(xy_km, 2L, ctr_o, "-")
  # Nunes & Pearson (2017) rejection-sampled rigid-body translation/rotation inside terrestrial M
  # Prevents ocean-edge nearest-neighbor clamping from creating degenerate zero-variance copies
  best_idx <- NULL; best_sc <- -1.0
  for (tr in seq_len(24L)) {
    ang <- stats::runif(1L, 0.0, 2.0 * pi)
    ca <- cos(ang); sa <- sin(ang)
    xy_rot <- cbind(xy_c[, 1L] * ca - xy_c[, 2L] * sa, xy_c[, 1L] * sa + xy_c[, 2L] * ca)
    anchor_m <- xy_m[sample.int(nm, 1L), ]
    xy_sh <- sweep(xy_rot, 2L, anchor_m, "+")
    if (requireNamespace("FNN", quietly = TRUE)) {
      nn <- FNN::get.knnx(xy_m, xy_sh, k = 1L)
      idx_nn <- as.integer(nn$nn.index[, 1L]); d2_min <- as.numeric(nn$nn.dist[, 1L])^2
    } else {
      idx_nn <- integer(n); d2_min <- numeric(n)
      for (i in seq_len(n)) {
        dd <- (xy_m[, 1L] - xy_sh[i, 1L])^2 + (xy_m[, 2L] - xy_sh[i, 2L])^2
        j <- which.min(dd); idx_nn[i] <- j; d2_min[i] <- dd[j]
      }
    }
    in_b <- mean(d2_min <= 45.0^2)
    u_fr <- length(unique(idx_nn)) / max(1.0, min(as.numeric(n), as.numeric(nm)))
    if (in_b >= 0.85 && u_fr >= 0.45) return(X_m_z[idx_nn, , drop = FALSE])
    sc <- in_b + u_fr
    if (sc > best_sc) { best_sc <- sc; best_idx <- idx_nn }
  }
  if (best_sc < 1.15) return(NULL)
  X_m_z[best_idx, , drop = FALSE]
}

.np_refit_exploratory_sep <- function(X_b, K, coords_geo, deme_km, min_sz = 3L) {
  # Refit K-component clustering on unit-standardized null realization X_b with symmetric size floor
  sds <- apply(X_b, 2L, stats::sd)
  if (any(!is.finite(sds) | sds <= 1e-8)) return(0.0)
  Xb_z <- sweep(sweep(X_b, 2L, colMeans(X_b), "-"), 2L, sds, "/")
  km <- tryCatch(stats::kmeans(Xb_z, centers = K, nstart = 8L, iter.max = 30L), error = function(e) NULL)
  if (is.null(km)) return(0.0)
  tb <- table(km$cluster)
  eff_min <- max(3L, min(as.integer(min_sz), as.integer(floor(0.20 * nrow(Xb_z)))))
  if (length(tb) < K || any(tb < eff_min)) return(0.0)
  compute_deme_weighted_mahal_sep_r(Xb_z, paste0("G", km$cluster), coords_geo, deme_km = deme_km)
}

run_nunes_pearson_biogeographic_null <- function(
  X_mat,
  coords_geo,
  group_vec,
  env_dir = NULL,
  pred_cols = NULL,
  mode = c("confirmatory", "exploratory"),
  B = 99L,
  seed = 42L,
  deme_km = 10.0,
  allopatric_gap_km = 150.0,
  is_allopatric_override = NULL,
  demo = FALSE,
  precomputed_bg = NULL
) {
  mode <- match.arg(mode)
  X_raw <- as.matrix(X_mat); storage.mode(X_raw) <- "double"
  coords_geo <- as.matrix(coords_geo)
  g_chr <- as.character(group_vec)
  ok <- !is.na(g_chr) & nzchar(trimws(g_chr)) & is.finite(coords_geo[, 1L]) & is.finite(coords_geo[, 2L]) & (rowSums(!is.finite(X_raw)) == 0L)
  fail_res <- list(
    p_nunes = 1.0, p_bisect = NA_real_, p_rigid_m = NA_real_,
    t_obs = 0.0, null_q95 = NA_real_, min_gap_km = NA_real_,
    null_regime = "Insufficient_Data", passes = FALSE
  )
  if (sum(ok) < 12L || ncol(X_raw) < 1L) return(fail_res)

  Xo_raw <- X_raw[ok, , drop = FALSE]
  co <- coords_geo[ok, , drop = FALSE]
  go <- g_chr[ok]
  ug <- sort(unique(go)); K <- length(ug)
  if (K < 2L || any(table(go) < 3L)) return(fail_res)

  keep_c <- apply(Xo_raw, 2L, function(v) is.finite(stats::sd(v)) && stats::sd(v) > 1e-8)
  if (!any(keep_c)) return(fail_res)
  Xo_raw <- Xo_raw[, keep_c, drop = FALSE]
  pcols <- if (!is.null(pred_cols) && length(pred_cols) == ncol(X_raw)) pred_cols[keep_c] else colnames(Xo_raw)
  mu_x <- colMeans(Xo_raw); sd_x <- pmax(apply(Xo_raw, 2L, stats::sd), 1e-8)
  Xo <- sweep(sweep(Xo_raw, 2L, mu_x, "-"), 2L, sd_x, "/")
  xy_km <- .np_project_xy_km(co)
  props <- as.numeric(table(go)) / length(go)
  min_gap <- .np_min_intergroup_gap_km(xy_km, go)
  is_allo <- if (!is.null(is_allopatric_override) && length(is_allopatric_override) >= 1L && !is.na(is_allopatric_override[1L])) {
    isTRUE(as.logical(is_allopatric_override[1L]))
  } else if (identical(mode, "confirmatory") && K == 2L && !isTRUE(demo) && exists("evaluate_biological_allopatry_barrier_r", mode = "function")) {
    al_c <- tryCatch(evaluate_biological_allopatry_barrier_r(co[go == ug[1L], , drop = FALSE], co[go == ug[2L], , drop = FALSE], env_dir = if (!is.null(env_dir)) env_dir else "data/environmental", demo = demo), error = function(e) NULL)
    if (!is.null(al_c)) isTRUE(al_c$is_verified_biological_allopatry) else (is.finite(min_gap) && (min_gap >= as.numeric(allopatric_gap_km)))
  } else {
    is.finite(min_gap) && (min_gap >= as.numeric(allopatric_gap_km))
  }
  t_obs <- compute_deme_weighted_mahal_sep_r(Xo, go, co, deme_km = deme_km)

  # Attempt real Accessible-M quadrature extraction when env_dir + named raster columns exist
  use_real_m <- FALSE; xy_m <- NULL; X_m_z <- NULL
  has_pre_bg <- !is.null(precomputed_bg) && is.list(precomputed_bg) && is.matrix(precomputed_bg$X_bg)
  if (!isTRUE(demo) && length(pcols) >= 2L && (has_pre_bg || (!is.null(env_dir) && nzchar(env_dir) && dir.exists(env_dir) && exists("sample_barve_m_from_quadrature_cache_r", mode = "function")))) {
    bm <- if (has_pre_bg) precomputed_bg else tryCatch(sample_barve_m_from_quadrature_cache_r(co, pcols, env_dir = env_dir, n_bg = max(1500L, 6L * nrow(co)), buffer_km = 300.0, seed = seed, demo = FALSE), error = function(e) NULL)
    if (!is.null(bm) && is.matrix(bm$X_bg) && nrow(bm$X_bg) >= max(40L, nrow(co)) && length(intersect(pcols, colnames(bm$X_bg))) >= max(2L, ceiling(0.60 * length(pcols)))) {
      sh <- intersect(pcols, colnames(bm$X_bg))
      idx_sh <- match(sh, pcols)
      xm <- bm$X_bg[, sh, drop = FALSE]
      pre_z <- all(abs(mu_x[idx_sh]) < 1e-4) && all(abs(sd_x[idx_sh] - 1.0) < 1e-4) && any(abs(colMeans(xm, na.rm = TRUE)) > 2.0 | apply(xm, 2L, stats::sd, na.rm = TRUE) > 5.0)
      xm_mu <- if (pre_z) colMeans(xm, na.rm = TRUE) else mu_x[idx_sh]
      xm_sd <- if (pre_z) pmax(apply(xm, 2L, stats::sd, na.rm = TRUE), 1e-8) else sd_x[idx_sh]
      xm_z <- sweep(sweep(xm, 2L, xm_mu, "-"), 2L, xm_sd, "/")
      if (all(is.finite(xm_z))) {
        use_real_m <- TRUE
        xy_m <- .np_project_xy_km(bm$coords)
        X_m_z <- xm_z
        if (length(sh) < ncol(Xo)) {
          Xo_m <- Xo[, idx_sh, drop = FALSE]
          t_obs_m <- compute_deme_weighted_mahal_sep_r(Xo_m, go, co, deme_km = deme_km)
        } else {
          t_obs_m <- t_obs
        }
      }
    }
  }
  if (!use_real_m) t_obs_m <- t_obs
  gp_null <- .np_fit_unimodal_spatial_gp_null_params(Xo, xy_km)
  min_sz_obs <- min(as.integer(table(go)))

  env_b <- suppressWarnings(as.integer(Sys.getenv("PLANTMATICS_NUNES_NULL_B", unset = Sys.getenv("PLANTMATICS_M_NULL_B", unset = ""))))
  B_n <- if (is.finite(env_b) && env_b >= 19L) max(19L, min(as.integer(B), env_b)) else max(39L, as.integer(B))
  nw <- if (B_n >= 8L && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(64L, B_n) else 1L

  eval_one_b <- function(b) {
    .np_rng_exec(as.integer(seed) + 2000L + as.integer(b), {
      tb_bis <- NA_real_
      if (identical(mode, "confirmatory") && !is_allo) {
        g_bis <- .np_random_spatial_bisection_labels(xy_km, props)
        tb_bis <- compute_deme_weighted_mahal_sep_r(Xo, g_bis, co, deme_km = deme_km)
      }
      X_rig <- if (use_real_m) .np_draw_rigid_body_m_matrix(xy_km, xy_m, X_m_z) else NULL
      if (is.null(X_rig)) X_rig <- .np_draw_unimodal_gp_matrix(gp_null)
      tb_rig <- if (identical(mode, "exploratory")) {
        .np_refit_exploratory_sep(X_rig, K, co, deme_km = deme_km, min_sz = min_sz_obs)
      } else {
        compute_deme_weighted_mahal_sep_r(X_rig, go, co, deme_km = deme_km)
      }
      c(bis = tb_bis, rig = tb_rig)
    })
  }
  if (nw > 1L) gc(FALSE)
  raw_b <- if (nw > 1L && exists("plantmatics_par_lapply", mode = "function")) {
    plantmatics_par_lapply(seq_len(B_n), eval_one_b, mc.cores = nw)
  } else {
    lapply(seq_len(B_n), eval_one_b)
  }
  mat_b <- do.call(rbind, raw_b)
  bis_v <- mat_b[, "bis"]; bis_v <- bis_v[is.finite(bis_v)]
  rig_v <- mat_b[, "rig"]; rig_v <- rig_v[is.finite(rig_v)]

  p_bis <- if (length(bis_v) >= 5L) (sum(bis_v >= t_obs) + 1.0) / (length(bis_v) + 1.0) else NA_real_
  p_rig <- if (length(rig_v) >= 5L) (sum(rig_v >= t_obs_m) + 1.0) / (length(rig_v) + 1.0) else 1.0

  if (identical(mode, "exploratory")) {
    p_final <- p_rig
    q95 <- if (length(rig_v) >= 5L) as.numeric(stats::quantile(rig_v, 0.95, names = FALSE)) else NA_real_
    reg_lbl <- if (use_real_m) "Exploratory_RigidBody_AccessibleM" else "Exploratory_LinearTrend_SpatialGP"
  } else if (is_allo) {
    p_final <- p_rig
    q95 <- if (length(rig_v) >= 5L) as.numeric(stats::quantile(rig_v, 0.95, names = FALSE)) else NA_real_
    reg_lbl <- if (use_real_m) "Confirmatory_Allopatric_RigidBody_M" else "Confirmatory_Allopatric_SpatialGP"
  } else {
    p_final <- max(c(p_bis, p_rig), na.rm = TRUE)
    q95 <- max(c(if (length(bis_v) >= 5L) as.numeric(stats::quantile(bis_v, 0.95, names = FALSE)) else -Inf,
                 if (length(rig_v) >= 5L) as.numeric(stats::quantile(rig_v, 0.95, names = FALSE)) else -Inf))
    if (!is.finite(q95)) q95 <- NA_real_
    reg_lbl <- if (use_real_m) "Confirmatory_Parapatric_Bisection_And_M" else "Confirmatory_Parapatric_Bisection_And_GP"
  }
  list(
    p_nunes = round(p_final, 4),
    p_bisect = if (is.finite(p_bis)) round(p_bis, 4) else NA_real_,
    p_rigid_m = round(p_rig, 4),
    t_obs = round(t_obs, 4),
    null_q95 = if (is.finite(q95)) round(q95, 4) else NA_real_,
    min_gap_km = round(min_gap, 1),
    null_regime = reg_lbl,
    passes = is.finite(p_final) && (p_final < 0.05)
  )
}
