if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/morphometrics/gmm_cda/step04_student_t_weights_utils.R
# Soft multivariate Student-t IRLS location/scatter estimation and continuous
# heavy-tail anchor precision weights w_i = (nu + p) / (nu + d_i^2) with exact
# F_{p, nu} extreme-anomaly gating (p < 0.001) replacing hard Gaussian chi-sq_0.95
# FastMCD anchor pruning. Pure POSIX ERE compliant.
# ==============================================================================

fit_student_t_loc_scatter_r <- function(X, nu = 5.0, max_iter = 25L, tol = 1e-4, ridge = 1e-5) {
  X <- as.matrix(X); storage.mode(X) <- "double"
  n <- nrow(X); p <- ncol(X)
  if (n == 0L || p == 0L) return(NULL)
  nu <- max(2.0, as.numeric(nu))
  mu <- apply(X, 2L, stats::median, na.rm = TRUE)
  mu[!is.finite(mu)] <- 0.0
  for (j in seq_len(p)) {
    bad <- !is.finite(X[, j]); if (any(bad)) X[bad, j] <- mu[j]
  }
  if (n <= p + 1L) {
    v_d <- apply(X, 2L, stats::var); v_d[!is.finite(v_d) | v_d <= 1e-8] <- 1.0
    S0 <- diag(v_d, nrow = p, ncol = p) + diag(ridge, nrow = p, ncol = p)
    return(list(center = mu, cov = S0, scale_mat = S0, weights = rep(1.0, n), d2 = rep(0.0, n), nu = nu))
  }
  S <- stats::cov(X); S[!is.finite(S)] <- 0.0
  S <- 0.5 * (S + t(S)) + diag(max(ridge, 1e-5 * max(mean(diag(S)), 1.0)), nrow = p, ncol = p)
  w <- rep(1.0, n); d2 <- rep(0.0, n)
  for (it in seq_len(as.integer(max_iter))) {
    S_inv <- tryCatch(solve(S), error = function(e) diag(1.0 / pmax(diag(S), 1e-5), nrow = p, ncol = p))
    xc <- sweep(X, 2L, mu, "-")
    d2 <- pmax(0.0, rowSums((xc %*% S_inv) * xc))
    w <- (nu + p) / (nu + d2)
    w_sum <- max(sum(w), 1e-12)
    mu_new <- colSums(X * w) / w_sum
    xc_new <- sweep(X, 2L, mu_new, "-")
    S_new <- crossprod(xc_new, xc_new * w) / max(1.0, as.numeric(n))
    S_new <- 0.5 * (S_new + t(S_new)) + diag(max(ridge, 1e-5 * max(mean(diag(S_new)), 1.0)), nrow = p, ncol = p)
    diff_mu <- sqrt(sum((mu_new - mu)^2)) / max(1.0, sqrt(sum(mu^2)))
    mu <- mu_new; S <- S_new
    if (is.finite(diff_mu) && diff_mu < tol) break
  }
  S_inv <- tryCatch(solve(S), error = function(e) diag(1.0 / pmax(diag(S), 1e-5), nrow = p, ncol = p))
  xc <- sweep(X, 2L, mu, "-")
  d2 <- pmax(0.0, rowSums((xc %*% S_inv) * xc))
  w_soft <- pmin(1.0, (nu + p) / (nu + d2))
  # Exact Fisher consistency factor c_cons so cov = c_cons * S is unbiased under N(mu, Sigma)
  q_grid <- stats::qchisq(stats::ppoints(200L), df = p)
  c_cons <- tryCatch(
    stats::uniroot(function(cc) mean(((nu + p) * q_grid) / ((nu / cc) + q_grid)) - p, interval = c(0.5, 6.0))$root,
    error = function(e) 1.0
  )
  if (!is.finite(c_cons) || c_cons < 1.0) c_cons <- 1.0
  df_adj <- max(1.0, as.numeric(n) / max(1.0, as.numeric(n) - 1.0))
  S_cov <- (c_cons * df_adj) * S
  list(center = as.numeric(mu), cov = S_cov, scale_mat = S, weights = as.numeric(w_soft), d2 = as.numeric(d2), nu = nu)
}

compute_student_t_anchor_weights_r <- function(X, mu, cov_mat, nu = 5.0, extreme_p = 0.001) {
  X <- as.matrix(X); storage.mode(X) <- "double"
  n <- nrow(X); p <- max(1L, ncol(X))
  nu <- max(2.0, as.numeric(nu))
  if (n == 0L) return(list(d2 = numeric(0), weights = numeric(0), is_extreme = logical(0), f_cut_d2 = NA_real_))
  S <- as.matrix(cov_mat)
  S <- 0.5 * (S + t(S)) + diag(1e-6, nrow = p, ncol = p)
  S_inv <- tryCatch(solve(S), error = function(e) diag(1.0 / pmax(diag(S), 1e-5), nrow = p, ncol = p))
  xc <- sweep(X, 2L, as.numeric(mu), "-")
  d2 <- pmax(0.0, rowSums((xc %*% S_inv) * xc))
  d2[!is.finite(d2)] <- NA_real_
  w_soft <- ifelse(is.finite(d2), pmin(1.0, (nu + p) / (nu + d2)), 1.0)
  f_cut_d2 <- as.numeric(p) * stats::qf(1.0 - max(1e-6, min(0.5, as.numeric(extreme_p))), df1 = p, df2 = nu)
  is_ext <- is.finite(d2) & (d2 > f_cut_d2)
  list(d2 = d2, weights = w_soft, is_extreme = is_ext, f_cut_d2 = f_cut_d2)
}
