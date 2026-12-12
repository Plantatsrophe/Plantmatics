#!/usr/bin/env Rscript
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/ecology/edaphic/step05_potts_mrf_em_utils.R
# Project: Plantmatics Species Delimitation & Morphometrics Pipeline (NCU)
# Description:
#   Boundary-Aware Spatial Graph Construction, Multivariate Student-t (nu = 8)
#   Density, Besag (1975) Pseudolikelihood Estimation of Spatial Coupling beta,
#   Precision-Weighted Potts-MRF EM, and clustvarsel SRUW BIC Variable Selection.
#   Pure POSIX ERE compliant (zero Perl escapes).
# ==============================================================================

.sm_encode_surficial_contrast <- function(v) {
  x <- trimws(ifelse(is.na(v), "", as.character(v)))
  out <- rep(NA_real_, length(x))
  out[x %in% c("Exposed_Bedrock_Thin_Colluvium", "Residual_Crystalline_Saprolite", "Carbonate_Karst_Residuum")] <- -1.0
  out[x %in% c("Residual_Mixed_Regolith", "Glacial_Till_Outwash", "Eolian_Loess_Sand")] <- 0.0
  out[x %in% c("Coastal_Marine_Sand", "Alluvial_Floodplain", "Organic_Wetland_Peat")] <- 1.0
  out
}

.sm_encode_macrostrat_contrast <- function(v) {
  x <- tolower(trimws(ifelse(is.na(v), "", as.character(v))))
  out <- rep(NA_real_, length(x))
  ok <- nzchar(x) & !(x %in% c("na", "unknown", "unknown_lithology", "mixed_other"))
  out[ok & grepl("felsic|granit|gneiss|mafic|ultramafic|serpent|metamorph|crystalline", x)] <- 1.0
  out[ok & !is.finite(out) & grepl("carbonate|limestone|dolomit|siliciclastic|sandstone|shale", x)] <- 0.0
  out[ok & !is.finite(out) & grepl("unconsolidated|coastal|alluv|marine|sand|peat", x)] <- -1.0
  out
}

.sm_boundary_regime_key <- function(df_sub) {
  n <- nrow(df_sub)
  ep3 <- rep("", n)
  if ("epa_l4_code" %in% names(df_sub)) {
    c4 <- trimws(ifelse(is.na(df_sub$epa_l4_code), "", as.character(df_sub$epa_l4_code)))
    ep3 <- sub("[A-Za-z]+$", "", c4)
  }
  if (!any(nzchar(ep3)) && "regional_group" %in% names(df_sub)) {
    rg <- trimws(ifelse(is.na(df_sub$regional_group), "", as.character(df_sub$regional_group)))
    rg[tolower(rg) %in% c("na", "unknown", "other_us", "unassigned_na")] <- ""
    ep3 <- rg
  }
  sf_r <- rep("", n)
  if ("surficial_material_class" %in% names(df_sub)) {
    sc <- .sm_encode_surficial_contrast(df_sub$surficial_material_class)
    sf_r <- ifelse(is.finite(sc) & sc < -0.5, "Rock", ifelse(is.finite(sc) & sc > 0.5, "Uncons", ifelse(is.finite(sc), "Mix", "")))
  }
  ms_r <- rep("", n)
  if ("macrostrat_lith_class" %in% names(df_sub)) {
    mc <- .sm_encode_macrostrat_contrast(df_sub$macrostrat_lith_class)
    ms_r <- ifelse(is.finite(mc) & mc > 0.5, "Cryst", ifelse(is.finite(mc) & mc < -0.5, "Uncons", ifelse(is.finite(mc), "Sed", "")))
  }
  list(ep3 = ep3, sf = sf_r, ms = ms_r)
}

.sm_compute_cross_boundary_kappa <- function(df_a, df_b = NULL, cross_kappa = 0.15) {
  bka <- .sm_boundary_regime_key(df_a)
  bkb <- if (is.null(df_b)) bka else .sm_boundary_regime_key(df_b)
  kappa <- matrix(1.0, nrow(df_a), if (is.null(df_b)) nrow(df_a) else nrow(df_b))
  for (nm in c("ep3", "sf", "ms")) {
    va <- bka[[nm]]; vb <- bkb[[nm]]
    all_v <- c(va, vb)
    if (sum(nzchar(all_v)) >= 6L && length(unique(all_v[nzchar(all_v)])) >= 2L) {
      diff_m <- outer(va, vb, function(a, b) nzchar(a) & nzchar(b) & (a != b))
      kappa[diff_m] <- pmin(kappa[diff_m], as.numeric(cross_kappa))
    }
  }
  kappa
}

.sm_build_boundary_potts_graph <- function(D_km, df_sub, disj_gap_km = 200.0, cross_kappa = 0.15, max_knn = 15L) {
  n <- nrow(D_km)
  if (n < 3L) return(matrix(0.0, n, n))
  knn_k <- min(8L, n - 1L)
  kth <- apply(D_km, 1L, function(r) {
    v <- sort(r[is.finite(r) & r > 0.0])
    if (length(v) == 0L) 30.0 else v[min(knn_k, length(v))]
  })
  ell <- max(15.0, min(120.0, stats::median(kth, na.rm = TRUE)))
  if (!is.finite(ell)) ell <- 40.0

  kappa <- .sm_compute_cross_boundary_kappa(df_sub, NULL, cross_kappa = cross_kappa)

  W <- kappa * exp(-D_km / ell)
  W[!is.finite(D_km) | (D_km >= as.numeric(disj_gap_km))] <- 0.0
  diag(W) <- 0.0
  if (n > (as.integer(max_knn) + 1L)) {
    for (i in seq_len(n)) {
      ord_i <- order(W[i, ], decreasing = TRUE)
      if (length(ord_i) > as.integer(max_knn)) W[i, ord_i[(as.integer(max_knn) + 1L):n]] <- 0.0
    }
  }
  W <- 0.5 * (W + t(W))
  rs <- rowSums(W)
  ok <- rs > 1e-12
  if (any(ok)) W[ok, ] <- sweep(W[ok, , drop = FALSE], 1L, rs[ok], "/")
  W
}

.sm_log_dmvt_nu <- function(X, mu, Sigma, nu = 8.0) {
  d <- ncol(X)
  S <- 0.5 * (Sigma + t(Sigma))
  tr_m <- max(1e-4, mean(pmax(diag(S), 1e-4)))
  S <- S + diag(1e-4 * tr_m, d, d)
  ch <- tryCatch(chol(S), error = function(e) chol(S + diag(0.05 * tr_m, d, d)))
  ldet <- 2.0 * sum(log(diag(ch)))
  R <- sweep(X, 2L, mu, "-")
  Z <- backsolve(ch, t(R), transpose = TRUE)
  d2 <- colSums(Z^2)
  c0 <- lgamma(0.5 * (nu + d)) - lgamma(0.5 * nu) - 0.5 * d * log(nu * pi) - 0.5 * ldet
  list(log_f = c0 - 0.5 * (nu + d) * log1p(d2 / nu), d2 = d2)
}

.sm_estimate_besag_beta <- function(R, W, pi_k, w_eff, beta_max = 1.5) {
  if (ncol(R) < 2L || sum(W) <= 1e-9) return(0.0)
  U <- W %*% R
  lpi <- log(pmax(pi_k, 1e-12))
  obj <- function(beta) {
    eta <- sweep(beta * U, 2L, lpi, "+")
    mx <- apply(eta, 1L, max)
    lse <- mx + log(rowSums(exp(eta - mx)))
    sum(w_eff * (rowSums(R * eta) - lse)) - 0.5 * sum(w_eff) * 0.04 * (beta^2)
  }
  opt <- tryCatch(stats::optimize(obj, interval = c(0.0, as.numeric(beta_max)), maximum = TRUE), error = function(e) NULL)
  if (is.null(opt) || !is.finite(opt$maximum)) return(0.0)
  if ((opt$objective - obj(0.0)) < 2.0) return(0.0)
  round(max(0.0, min(as.numeric(beta_max), opt$maximum)), 4)
}

.sm_fit_potts_student_t_em <- function(X, W, w_eff, K, nu = 8.0, seed = 42L, max_iter = 45L) {
  n <- nrow(X); d <- ncol(X)
  w_sum <- sum(w_eff)
  if (K == 1L) {
    mu <- as.numeric(colSums(X * w_eff) / w_sum)
    R0 <- sweep(X, 2L, mu, "-")
    S0 <- crossprod(R0 * sqrt(w_eff)) / max(1.0, w_sum)
    tr0 <- max(1e-4, mean(pmax(diag(S0), 1e-4)))
    S0 <- 0.95 * S0 + 0.05 * diag(tr0, d, d)
    ev <- .sm_log_dmvt_nu(X, mu, S0, nu = nu)
    ll <- sum(w_eff * ev$log_f)
    npar <- d + d * (d + 1L) / 2.0
    bic <- 2.0 * ll - npar * log(max(2.0, w_sum))
    return(list(K = 1L, R = matrix(1.0, n, 1L), cls = rep(1L, n), mus = matrix(mu, nrow = 1L), Sigmas = list(S0), pi = 1.0, beta = 0.0, ll = ll, bic = bic, icl = bic))
  }

  R <- NULL
  if (requireNamespace("mclust", quietly = TRUE)) {
    mc <- .np_rng_exec(seed + K, tryCatch(mclust::Mclust(X, G = K, modelNames = c("EII", "EEI", "EEE", "EVI", "EVE", "EEV"), prior = mclust::priorControl(), verbose = FALSE), error = function(e) NULL))
    if (!is.null(mc) && is.matrix(mc$z) && ncol(mc$z) == K) R <- mc$z
  }
  if (is.null(R)) {
    km <- .np_rng_exec(seed + K, tryCatch(stats::kmeans(X, centers = K, nstart = 15L, iter.max = 40L), error = function(e) NULL))
    if (is.null(km)) return(NULL)
    R <- matrix(0.05 / max(1L, K - 1L), n, K)
    for (i in seq_len(n)) R[i, km$cluster[i]] <- 0.95
  }
  R <- pmax(R, 1e-6); R <- sweep(R, 1L, rowSums(R), "/")

  pi_k <- pmax(1e-3, colSums(R * w_eff) / w_sum); pi_k <- pi_k / sum(pi_k)
  beta <- 0.0
  mus <- matrix(0.0, K, d); Sigmas <- vector("list", K)
  S_tot <- stats::cov(X); S_tot[!is.finite(S_tot)] <- 0.0; S_tot <- 0.5 * (S_tot + t(S_tot))
  tr_tot <- max(1e-4, mean(pmax(diag(S_tot), 1e-4)))

  for (it in seq_len(as.integer(max_iter))) {
    U_t <- matrix(1.0, n, K)
    if (it > 1L) {
      for (k in seq_len(K)) {
        ev_k <- .sm_log_dmvt_nu(X, mus[k, ], Sigmas[[k]], nu = nu)
        U_t[, k] <- (nu + d) / (nu + pmax(0.0, ev_k$d2))
      }
    }
    S_pool <- matrix(0.0, d, d); S_raw <- vector("list", K); nk_v <- numeric(K)
    for (k in seq_len(K)) {
      ak <- w_eff * R[, k] * U_t[, k]
      sk <- sum(ak); nk_v[k] <- sum(w_eff * R[, k])
      if (!is.finite(sk) || sk <= 1e-6) return(NULL)
      mus[k, ] <- as.numeric(colSums(X * ak) / sk)
      Rk <- sweep(X, 2L, mus[k, ], "-")
      S_raw[[k]] <- crossprod(Rk * sqrt(ak)) / max(1e-6, nk_v[k])
      S_pool <- S_pool + (nk_v[k] / w_sum) * S_raw[[k]]
    }
    S_pool <- 0.5 * (S_pool + t(S_pool)) + diag(max(0.10, 0.08 * tr_tot), d, d)
    for (k in seq_len(K)) {
      Sk <- 0.60 * S_raw[[k]] + 0.40 * S_pool
      Sk <- 0.5 * (Sk + t(Sk)) + diag(max(0.10, 0.08 * tr_tot), d, d)
      diag(Sk) <- pmax(diag(Sk), 0.12)
      Sigmas[[k]] <- Sk
    }
    pi_k <- pmax(1e-3, nk_v / w_sum); pi_k <- pi_k / sum(pi_k)
    beta <- .sm_estimate_besag_beta(R, W, pi_k, w_eff, beta_max = 1.5)

    U_sp <- if (beta > 0.0) W %*% R else matrix(0.0, n, K)
    lpi <- log(pmax(pi_k, 1e-12))
    log_pr <- sweep(beta * U_sp, 2L, lpi, "+")
    mx_p <- apply(log_pr, 1L, max)
    log_pr <- sweep(log_pr, 1L, mx_p + log(rowSums(exp(log_pr - mx_p))), "-")

    log_em <- matrix(0.0, n, K)
    for (k in seq_len(K)) log_em[, k] <- .sm_log_dmvt_nu(X, mus[k, ], Sigmas[[k]], nu = nu)$log_f
    log_post <- log_pr + log_em
    mx_j <- apply(log_post, 1L, max)
    R_new <- exp(log_post - (mx_j + log(rowSums(exp(log_post - mx_j)))))
    R_new <- pmax(R_new, 1e-12); R_new <- sweep(R_new, 1L, rowSums(R_new), "/")
    if (max(abs(R_new - R)) < 1e-5) { R <- R_new; break }
    R <- R_new
  }

  U_sp <- if (beta > 0.0) W %*% R else matrix(0.0, n, K)
  lpi <- log(pmax(pi_k, 1e-12))
  log_pr <- sweep(beta * U_sp, 2L, lpi, "+")
  mx_p <- apply(log_pr, 1L, max)
  log_pr <- sweep(log_pr, 1L, mx_p + log(rowSums(exp(log_pr - mx_p))), "-")
  log_em <- matrix(0.0, n, K)
  for (k in seq_len(K)) log_em[, k] <- .sm_log_dmvt_nu(X, mus[k, ], Sigmas[[k]], nu = nu)$log_f
  log_joint <- log_pr + log_em
  mx_j <- apply(log_joint, 1L, max)
  ll <- sum(w_eff * (mx_j + log(rowSums(exp(log_joint - mx_j)))))
  npar <- (K - 1L) + K * d + 1.0 + (1.0 + 0.35 * (K - 1.0)) * (d * (d + 1L) / 2.0)
  bic <- 2.0 * ll - npar * log(max(2.0, w_sum))
  icl <- bic + 2.0 * sum(w_eff * rowSums(R * log(pmax(R, 1e-300))))
  list(K = K, R = R, cls = max.col(R, ties.method = "first"), mus = mus, Sigmas = Sigmas, pi = pi_k, beta = beta, ll = ll, bic = bic, icl = icl)
}

.sm_select_substrate_vars_clustvarsel <- function(X_z, k_cap, seed = 42L) {
  p <- ncol(X_z); cn <- colnames(X_z)
  if (p <= 3L) return(cn)
  keep_nc <- integer(0)
  for (j in seq_len(p)) {
    if (length(keep_nc) == 0L) { keep_nc <- j; next }
    cors <- vapply(keep_nc, function(s) abs(suppressWarnings(stats::cor(X_z[, j], X_z[, s]))), numeric(1))
    if (all(!is.finite(cors) | cors <= 0.96)) keep_nc <- c(keep_nc, j)
  }
  X_nc <- X_z[, keep_nc, drop = FALSE]
  if (ncol(X_nc) <= 3L || !requireNamespace("clustvarsel", quietly = TRUE) || !requireNamespace("mclust", quietly = TRUE)) {
    return(colnames(X_nc))
  }
  suppressPackageStartupMessages({ library(mclust); library(clustvarsel) })
  cv <- .np_rng_exec(seed, tryCatch(
    clustvarsel::clustvarsel(
      data = X_nc, G = seq_len(min(3L, as.integer(k_cap))),
      search = "greedy", direction = "forward",
      emModels1 = "E", emModels2 = c("EII", "EEI", "EEE"),
      BIC.diff = 10.0, parallel = FALSE, verbose = FALSE
    ),
    error = function(e) NULL
  ))
  if (!is.null(cv) && length(cv$subset) >= 2L) {
    sel <- intersect(names(cv$subset), colnames(X_nc))
    if (length(sel) >= 2L) return(sel)
  }
  if (!is.null(cv) && length(cv$subset) == 1L) {
    s1 <- intersect(names(cv$subset), colnames(X_nc))
    if (length(s1) == 1L) {
      rem <- setdiff(colnames(X_nc), s1)
      if (length(rem) > 0L) {
        c1 <- vapply(rem, function(r) abs(suppressWarnings(stats::cor(X_nc[, s1], X_nc[, r]))), numeric(1))
        return(c(s1, rem[which.min(ifelse(is.finite(c1), c1, 1.0))]))
      }
      return(s1)
    }
  }
  colnames(X_nc)
}
