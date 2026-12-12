# ==============================================================================
# Module: plantmatics/genomics/phylo/step06_msr_mlpe_utils.R
# Project: Plantmatics | Affiliation: UNC-Chapel Hill Herbarium (NCU)
#
# Description:
#   Moran Spectral Randomization (MSR; Wagner & Dray 2015 / Crabot et al. 2019),
#   species-conditioned dbMEM partial RDA with MSR significance testing, and
#   exact closed-form Clarke et al. (2002) MLPE node-random-effects GLS mixed
#   models with node-effective AICc penalized by N = m individuals.
# ==============================================================================

if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)

build_msr_spatial_basis_r <- function(d_geo) {
  d_geo <- as.matrix(d_geo); storage.mode(d_geo) <- "numeric"; m <- nrow(d_geo)
  if (m < 3L || ncol(d_geo) != m) return(NULL)
  in_t <- rep(FALSE, m); in_t[1L] <- TRUE; mst_edges <- numeric(m - 1L)
  for (st in seq_len(m - 1L)) {
    sub_d <- d_geo[in_t, !in_t, drop = FALSE]; pos <- which.min(sub_d)
    mst_edges[st] <- sub_d[pos]; v_i <- which(!in_t)[((pos - 1L) %/% sum(in_t)) + 1L]; in_t[v_i] <- TRUE
  }
  h_scale <- max(1.0, max(mst_edges, na.rm = TRUE))
  W <- exp(-d_geo / h_scale); diag(W) <- 0.0
  if (!all(is.finite(W)) || sum(W) <= 1e-12) { W <- 1.0 / (1.0 + pmax(d_geo, 0.0)); diag(W) <- 0.0 }
  r_mu <- rowMeans(W); c_mu <- colMeans(W); g_mu <- mean(W)
  W_c <- W - outer(r_mu, rep(1.0, m)) - outer(rep(1.0, m), c_mu) + g_mu
  W_c <- 0.5 * (W_c + t(W_c))
  ev <- eigen(W_c, symmetric = TRUE)
  i_const <- which.max(abs(colSums(ev$vectors)))
  V <- ev$vectors[, -i_const, drop = FALSE]; lam <- ev$values[-i_const]
  list(V = V, eig = lam, pos_idx = which(lam > 1e-10), neg_idx = which(lam <= 1e-10), W_c = W_c, m = m)
}

precompute_msr_draws_r <- function(msr_basis, n_perm, seed = 202611L) {
  if (is.null(msr_basis) || n_perm < 1L) return(NULL)
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  old_seed <- if (had_seed) get(".Random.seed", envir = .GlobalEnv, inherits = FALSE) else NULL
  on.exit({
    if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  set.seed(as.integer(seed))
  split_pairs <- function(idx) {
    k <- length(idx)
    if (k < 2L) return(list(p1 = integer(0), p2 = integer(0), sing = idx))
    np <- as.integer(floor(k / 2L))
    list(p1 = idx[seq.int(1L, 2L * np - 1L, by = 2L)], p2 = idx[seq.int(2L, 2L * np, by = 2L)],
         sing = if ((2L * np) < k) idx[k] else integer(0))
  }
  pp <- split_pairs(msr_basis$pos_idx); np <- split_pairs(msr_basis$neg_idx)
  p1 <- c(pp$p1, np$p1); p2 <- c(pp$p2, np$p2); sing <- c(pp$sing, np$sing)
  n_pr <- length(p1); n_sg <- length(sing); n_b <- as.integer(n_perm)
  draws <- lapply(seq_len(n_b), function(b) {
    th <- if (n_pr > 0L) stats::runif(n_pr, 0.0, 2.0 * pi) else numeric(0)
    rf <- if (n_pr > 0L) sample(c(-1.0, 1.0), n_pr, replace = TRUE) else numeric(0)
    sg <- if (n_sg > 0L) sample(c(-1.0, 1.0), n_sg, replace = TRUE) else numeric(0)
    list(cth = cos(th), sth = sin(th), rf = rf, sg = sg)
  })
  list(p1 = p1, p2 = p2, sing = sing, draws = draws)
}

apply_msr_draw_r <- function(X_std, msr_basis, draw_spec, draw_idx) {
  C <- crossprod(msr_basis$V, X_std); C_star <- C
  dr <- draw_spec$draws[[draw_idx]]; p1 <- draw_spec$p1; p2 <- draw_spec$p2; sing <- draw_spec$sing
  if (length(p1) > 0L) {
    r1 <- C[p1, , drop = FALSE]; r2 <- C[p2, , drop = FALSE]
    C_star[p1, ] <- sweep(r1, 1L, dr$cth, "*") - sweep(r2, 1L, dr$sth * dr$rf, "*")
    C_star[p2, ] <- sweep(r1, 1L, dr$sth, "*") + sweep(r2, 1L, dr$cth * dr$rf, "*")
  }
  if (length(sing) > 0L) C_star[sing, ] <- sweep(C[sing, , drop = FALSE], 1L, dr$sg, "*")
  msr_basis$V %*% C_star
}

.qr_constrained_ss_r <- function(Y_res, E_mat, Q_C) {
  E_res <- if (!is.null(Q_C) && ncol(Q_C) > 0L) E_mat - Q_C %*% crossprod(Q_C, E_mat) else E_mat
  qr_e <- qr(E_res); rk <- qr_e$rank; if (rk < 1L) return(0.0)
  Q_e <- qr.Q(qr_e)[, seq_len(rk), drop = FALSE]
  sum(crossprod(Q_e, Y_res)^2)
}

.adj_partial_r2_qr_r <- function(Y, X, Z = NULL) {
  n <- nrow(Y); Y_c <- scale(Y, center = TRUE, scale = FALSE); ss_tot <- sum(Y_c^2)
  if (!is.finite(ss_tot) || ss_tot <= 1e-12) return(NA_real_)
  q_full <- qr(cbind(1.0, X, Z)); rk_f <- q_full$rank; if (rk_f >= n) return(NA_real_)
  r2_f <- sum(crossprod(qr.Q(q_full)[, seq_len(rk_f), drop = FALSE], Y_c)^2) / ss_tot
  adj_f <- 1.0 - (1.0 - r2_f) * (n - 1.0) / max(1.0, n - rk_f)
  if (is.null(Z) || ncol(Z) == 0L) return(max(0.0, min(1.0, adj_f)))
  q_z <- qr(cbind(1.0, Z)); rk_z <- q_z$rank
  r2_z <- sum(crossprod(qr.Q(q_z)[, seq_len(rk_z), drop = FALSE], Y_c)^2) / ss_tot
  adj_z <- 1.0 - (1.0 - r2_z) * (n - 1.0) / max(1.0, n - rk_z)
  max(0.0, min(1.0, adj_f - adj_z))
}

compute_msr_partial_rda_r <- function(eco_mat, lat, lon, d_geno_sub, species_vec = NULL, min_localities = 10L, n_perm = 199L, seed = 202611L) {
  na_res <- list(r2_spatial = NA_real_, r2_nonspatial = NA_real_, msr_p_ibe = NA_real_, method = "insufficient_localities")
  n <- nrow(d_geno_sub); if (n < as.integer(min_localities)) return(na_res)
  use_idx <- seq_len(n); Z_sp <- NULL
  if (!is.null(species_vec) && length(species_vec) == n) {
    sp_c <- trimws(as.character(species_vec)); sp_c[is.na(sp_c)] <- ""; u_sp <- sort(unique(sp_c[nzchar(sp_c)]))
    if (length(u_sp) >= 2L) {
      if ((n - length(u_sp) - max(1L, floor(n / 3L)) - 2L) >= 3L) {
        Z_sp <- stats::model.matrix(~ factor(sp_c))[, -1L, drop = FALSE]
      } else {
        tab_sp <- sort(table(sp_c[nzchar(sp_c)]), decreasing = TRUE)
        if (as.integer(tab_sp[1L]) < as.integer(min_localities)) return(na_res)
        use_idx <- which(sp_c == names(tab_sp)[1L])
      }
    }
  }
  loc_keys <- sprintf("%.4f_%.4f", round(lat[use_idx], 4), round(lon[use_idx], 4))
  if (length(unique(loc_keys)) < as.integer(min_localities)) return(na_res)
  d_sub <- d_geno_sub[use_idx, use_idx, drop = FALSE]
  pco <- tryCatch(stats::cmdscale(stats::as.dist(d_sub), k = min(6L, length(use_idx) - 2L), eig = TRUE), error = function(e) NULL)
  if (is.null(pco) || !is.matrix(pco$points) || ncol(pco$points) < 1L) return(na_res)
  Y <- pco$points[, seq_len(min(ncol(pco$points), max(1L, sum(pco$eig > 1e-8)))), drop = FALSE]
  d_geo_sub <- if (exists("packera_haversine_km", mode = "function")) packera_haversine_km(lat[use_idx], lon[use_idx], pairwise = TRUE, earth_radius_km = 6371.0088) else as.matrix(stats::dist(cbind(lon[use_idx], lat[use_idx])))
  diag(d_geo_sub) <- 0.0
  msr_b <- build_msr_spatial_basis_r(d_geo_sub); if (is.null(msr_b) || length(msr_b$pos_idx) < 1L) return(na_res)
  k_s <- min(length(msr_b$pos_idx), max(1L, floor(length(use_idx) / 3L)))
  S_mat <- msr_b$V[, msr_b$pos_idx[seq_len(k_s)], drop = FALSE]; colnames(S_mat) <- paste0("dbMEM", seq_len(k_s))
  S_df <- as.data.frame(S_mat); Z_df <- if (!is.null(Z_sp)) as.data.frame(Z_sp) else NULL
  r2_sp_only <- if (requireNamespace("vegan", quietly = TRUE)) tryCatch({
    fit_s <- if (is.null(Z_df)) vegan::rda(Y, S_df) else vegan::rda(Y, S_df, Z_df)
    max(0.0, min(1.0, as.numeric(vegan::RsquareAdj(fit_s)$adj.r.squared)))
  }, error = function(e) .adj_partial_r2_qr_r(Y, S_mat, Z_sp)) else .adj_partial_r2_qr_r(Y, S_mat, Z_sp)
  if (is.null(eco_mat) || !is.matrix(eco_mat) || ncol(eco_mat) == 0L) {
    return(list(r2_spatial = r2_sp_only, r2_nonspatial = NA_real_, msr_p_ibe = NA_real_, method = "dbmem_rda_spatial_only"))
  }
  E_raw <- eco_mat[use_idx, , drop = FALSE]
  keep_e <- apply(E_raw, 2L, function(v) sum(is.finite(v)) >= max(4L, ceiling(0.75 * length(v))) && isTRUE(stats::sd(v, na.rm = TRUE) > 1e-8))
  if (!any(keep_e)) return(list(r2_spatial = r2_sp_only, r2_nonspatial = NA_real_, msr_p_ibe = NA_real_, method = "dbmem_rda_spatial_only"))
  E_use <- E_raw[, keep_e, drop = FALSE]
  for (j in seq_len(ncol(E_use))) { v <- E_use[, j]; v[!is.finite(v)] <- stats::median(v[is.finite(v)]); E_use[, j] <- (v - mean(v)) / max(1e-8, stats::sd(v)) }
  E_df <- as.data.frame(E_use)
  if (requireNamespace("vegan", quietly = TRUE)) while (ncol(E_df) > 1L) {
    vifs <- tryCatch(vegan::vif.cca(vegan::rda(Y ~ ., data = E_df)), error = function(e) numeric(0))
    if (length(vifs) == 0L || !any(is.finite(vifs) & vifs > 10.0)) break
    drop_nm <- names(which.max(vifs)); if (is.null(drop_nm) || !(drop_nm %in% names(E_df))) break
    E_df[[drop_nm]] <- NULL
  }
  max_e <- max(1L, length(use_idx) - ncol(S_mat) - (if (is.null(Z_sp)) 0L else ncol(Z_sp)) - 2L)
  if (ncol(E_df) > max_e) E_df <- E_df[, seq_len(max_e), drop = FALSE]
  E_std <- as.matrix(E_df); C_mat <- cbind(1.0, S_mat, Z_sp); C_df <- if (is.null(Z_df)) S_df else cbind(S_df, Z_df)
  E_plus_Z <- if (is.null(Z_df)) E_df else cbind(E_df, Z_df)
  r2_env <- if (requireNamespace("vegan", quietly = TRUE)) tryCatch(max(0.0, min(1.0, as.numeric(vegan::RsquareAdj(vegan::rda(Y, E_df, C_df))$adj.r.squared))), error = function(e) .adj_partial_r2_qr_r(Y, E_std, cbind(S_mat, Z_sp))) else .adj_partial_r2_qr_r(Y, E_std, cbind(S_mat, Z_sp))
  r2_sp <- if (requireNamespace("vegan", quietly = TRUE)) tryCatch(max(0.0, min(1.0, as.numeric(vegan::RsquareAdj(vegan::rda(Y, S_df, E_plus_Z))$adj.r.squared))), error = function(e) .adj_partial_r2_qr_r(Y, S_mat, cbind(E_std, Z_sp))) else .adj_partial_r2_qr_r(Y, S_mat, cbind(E_std, Z_sp))
  qr_c <- qr(C_mat); Q_C <- qr.Q(qr_c)[, seq_len(qr_c$rank), drop = FALSE]
  Y_res <- Y - Q_C %*% crossprod(Q_C, Y); ss_obs <- .qr_constrained_ss_r(Y_res, E_std, Q_C)
  nb <- max(19L, as.integer(n_perm)); msr_dr <- precompute_msr_draws_r(msr_b, nb, seed = seed)
  eval_b <- function(idx_v) sum(vapply(idx_v, function(b) as.integer(.qr_constrained_ss_r(Y_res, apply_msr_draw_r(E_std, msr_b, msr_dr, b), Q_C) >= ss_obs - 1e-12), integer(1L)))
  nw <- if (nb >= 99L && exists("plantmatics_par_lapply", mode = "function") && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(64L, ceiling(nb / 16L)) else 1L
  ge_c <- if (nw > 1L) Reduce("+", plantmatics_par_lapply(parallel::splitIndices(nb, nw), eval_b, mc.cores = nw)) else eval_b(seq_len(nb))
  list(r2_spatial = if (is.finite(r2_sp)) r2_sp else r2_sp_only, r2_nonspatial = if (is.finite(r2_env)) r2_env else NA_real_,
       msr_p_ibe = (ge_c + 1.0) / (nb + 1.0), method = "dbmem_partial_rda_msr")
}

mlpe_logdet_v_r <- function(m, rho) {
  if (!is.finite(rho) || rho <= 1e-12 || m < 3L) return(0.0)
  rho_c <- min(0.495, max(0.0, rho)); denom_1 <- 1.0 - 2.0 * rho_c; lam <- rho_c / denom_1
  n_pairs <- 0.5 * m * (m - 1.0)
  n_pairs * log(denom_1) + log(1.0 + 2.0 * lam * (m - 1.0)) + (m - 1.0) * log(1.0 + lam * (m - 2.0))
}

mlpe_apply_vinv_r <- function(U, iu, ju, m, rho) {
  U <- as.matrix(U)
  if (!is.finite(rho) || rho <= 1e-12 || m < 3L) return(U)
  rho_c <- min(0.495, max(0.0, rho)); denom_1 <- 1.0 - 2.0 * rho_c; lam <- rho_c / denom_1
  a <- 1.0 + lam * (m - 2.0); b <- 1.0 + 2.0 * lam * (m - 1.0); p <- ncol(U)
  S <- matrix(0.0, nrow = m, ncol = p)
  S[seq_len(m - 1L), ] <- rowsum(U, iu, reorder = TRUE)
  S[2:m, ] <- S[2:m, , drop = FALSE] + rowsum(U, ju, reorder = TRUE)
  W <- (S - (lam / b) * matrix(colSums(S), nrow = m, ncol = p, byrow = TRUE)) / a
  (U - lam * (W[iu, , drop = FALSE] + W[ju, , drop = FALSE])) / denom_1
}

fit_mlpe_gls_r <- function(X, y, iu, ju, m, fixed_rho = NULL) {
  X <- as.matrix(X); y_v <- as.numeric(y); n_p <- length(y_v); k_fe <- ncol(X)
  eval_rho <- function(rho) {
    Vx <- mlpe_apply_vinv_r(X, iu, ju, m, rho); Vy <- mlpe_apply_vinv_r(y_v, iu, ju, m, rho)
    XtVX <- crossprod(X, Vx); XtVy <- crossprod(X, Vy)
    rc_v <- suppressWarnings(tryCatch(rcond(XtVX), error = function(e) 0.0))
    beta <- if (is.finite(rc_v) && rc_v >= 1e-10) as.numeric(solve(XtVX, XtVy)) else as.numeric(solve(XtVX + diag(1e-6 * max(1.0, mean(diag(XtVX))), k_fe), XtVy))
    r <- y_v - as.numeric(X %*% beta); Vr <- as.numeric(Vy) - as.numeric(Vx %*% beta)
    q_val <- max(1e-12, sum(r * Vr)); s2 <- q_val / n_p
    ll <- -0.5 * n_p * (log(2.0 * pi) + log(s2) + 1.0) - 0.5 * mlpe_logdet_v_r(m, rho)
    list(beta = beta, rho = rho, sigma2_tot = s2, loglik = ll)
  }
  if (!is.null(fixed_rho) && is.finite(fixed_rho)) {
    best <- eval_rho(min(0.495, max(0.0, as.numeric(fixed_rho))))
  } else {
    f0 <- eval_rho(0.0)
    opt <- tryCatch(stats::optimize(function(r) eval_rho(r)$loglik, interval = c(0.0, 0.495), maximum = TRUE, tol = 1e-4), error = function(e) NULL)
    best <- if (!is.null(opt) && is.finite(opt$objective) && opt$objective > f0$loglik) eval_rho(opt$maximum) else f0
  }
  names(best$beta) <- colnames(X)
  v_fit <- if (k_fe <= 1L) 0.0 else stats::var(as.numeric(X %*% best$beta))
  r2_m <- if (is.finite(v_fit) && v_fit > 0.0) max(0.0, min(1.0, v_fit / max(1e-12, v_fit + best$sigma2_tot))) else 0.0
  kp_mlpe <- as.numeric(k_fe + 2L)
  aicc_node <- -2.0 * best$loglik + 2.0 * kp_mlpe + (2.0 * kp_mlpe * (kp_mlpe + 1.0)) / max(1.0, as.numeric(m) - kp_mlpe - 1.0)
  c(best, list(r2_marginal = r2_m, aicc_node = aicc_node, k_mlpe = as.integer(kp_mlpe)))
}
