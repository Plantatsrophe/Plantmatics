# Non-Gaussian Tail & Over-Splitting Guards: ICL Profiling and Parametric Bootstrap LRT
# Protocol Reference: UNC-BOT-SOP-2026-04-REV5 (Biernacki, Celeux & Govaert 2000; McLachlan 1987)

if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)

.save_random_seed <- function() {
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  list(had_seed = had_seed, old_seed = if (had_seed) get(".Random.seed", envir = .GlobalEnv, inherits = FALSE) else NULL)
}

.restore_random_seed <- function(seed_state) {
  if (isTRUE(seed_state$had_seed)) assign(".Random.seed", seed_state$old_seed, envir = .GlobalEnv)
  else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
}

.ensure_mclust_attached <- function() {
  has_mclust <- requireNamespace("mclust", quietly = TRUE)
  if (has_mclust && !("package:mclust" %in% search())) tryCatch(suppressPackageStartupMessages(attachNamespace("mclust")), error = function(e) NULL)
  has_mclust
}

.kmeans_soft_responsibilities <- function(X_mat, k_val, seed_i) {
  n_r <- nrow(X_mat); set.seed(seed_i)
  km <- tryCatch(stats::kmeans(X_mat, centers = k_val, nstart = 5L), error = function(e) NULL)
  if (is.null(km) || is.null(km$centers)) return(matrix(1.0 / k_val, nrow = n_r, ncol = k_val))
  d2 <- matrix(0.0, nrow = n_r, ncol = k_val)
  for (j in seq_len(k_val)) d2[, j] <- rowSums(sweep(X_mat, 2L, km$centers[j, ], "-")^2)
  w <- exp(-0.5 * sweep(d2, 1L, apply(d2, 1L, min), "-")); rs <- rowSums(w); rs[!is.finite(rs) | rs <= 0.0] <- 1.0
  w / rs
}

compute_gmm_icl_profile <- function(X_core, bic_table, modelNames = NULL, pure_res = NULL, seed = 42L, k_entropies = attr(bic_table, "k_entropies")) {
  seed_state <- .save_random_seed(); on.exit(.restore_random_seed(seed_state), add = TRUE)
  X_core <- as.matrix(X_core); storage.mode(X_core) <- "double"; n_core <- nrow(X_core)
  seed_i <- as.integer(if (!is.null(seed) && is.finite(seed)) seed else 42L)
  k_vec <- as.integer(bic_table$K); bic_vec <- as.numeric(bic_table$BIC)
  icl_vec <- rep(NA_real_, length(k_vec)); ent_vec <- rep(NA_real_, length(k_vec))
  bic_model_cols <- grep("^BIC_", names(bic_table), value = TRUE); has_mclust <- .ensure_mclust_attached()
  pre_ok <- if (!is.null(k_entropies) && !is.null(names(k_entropies))) names(k_entropies)[is.finite(as.numeric(k_entropies))] else character(0)
  eval_icl_k <- function(i) {
    k_val <- k_vec[i]; bic_val <- bic_vec[i]; if (!is.finite(k_val) || !is.finite(bic_val)) return(c(NA_real_, NA_real_))
    if (k_val <= 1L) return(c(bic_val, 0.0))
    k_nm <- as.character(k_val)
    if (k_nm %in% pre_ok) { ent_p <- max(0.0, as.numeric(k_entropies[[k_nm]])); return(c(bic_val - 2.0 * ent_p, ent_p)) }
    win_model_k <- modelNames
    if (length(bic_model_cols) > 0L) {
      row_bics <- as.numeric(unlist(bic_table[i, bic_model_cols, drop = TRUE])); row_bics[!is.finite(row_bics)] <- NA_real_
      if (any(!is.na(row_bics))) win_model_k <- sub("^BIC_", "", bic_model_cols[which.max(row_bics)])
    }
    z_raw <- NULL
    if (has_mclust) {
      ctrl_i <- mclust::emControl(itmax = c(180L, 180L), tol = c(1e-5, sqrt(.Machine$double.eps)))
      init_i <- if (n_core > 1500L) list(subset = sort(order(X_core[, 1L])[unique(round(seq(1L, n_core, length.out = 1500L)))])) else NULL
      set.seed(seed_i); fit_k <- tryCatch(mclust::Mclust(X_core, G = k_val, modelNames = win_model_k, control = ctrl_i, initialization = init_i, verbose = FALSE), error = function(e) NULL)
      if (is.null(fit_k) && !identical(win_model_k, modelNames)) { set.seed(seed_i); fit_k <- tryCatch(mclust::Mclust(X_core, G = k_val, modelNames = modelNames, control = ctrl_i, initialization = init_i, verbose = FALSE), error = function(e) NULL) }
      if (!is.null(fit_k) && !is.null(fit_k$z)) z_raw <- fit_k$z
    }
    if (is.null(z_raw) && !is.null(pure_res) && !is.null(pure_res$best) && identical(as.integer(pure_res$best$k), k_val) && !is.null(pure_res$best$z) && nrow(pure_res$best$z) == n_core) z_raw <- pure_res$best$z
    if (is.null(z_raw) && exists("fit_gmm_em_pure", mode = "function")) {
      pure_k <- tryCatch(fit_gmm_em_pure(X_core, max_k = k_val, seed = seed_i), error = function(e) NULL)
      if (!is.null(pure_k) && !is.null(pure_k$best) && identical(as.integer(pure_k$best$k), k_val) && nrow(pure_k$best$z) == n_core) z_raw <- pure_k$best$z
    }
    if (is.null(z_raw)) z_raw <- .kmeans_soft_responsibilities(X_core, k_val, seed_i)
    z_mat <- matrix(as.numeric(z_raw), nrow = n_core, ncol = k_val); z_mat[!is.finite(z_mat)] <- 1.0 / k_val
    ent_k <- -sum(z_mat * log(pmax(z_mat, 1e-12))); c(bic_val - 2.0 * ent_k, ent_k)
  }
  n_miss <- sum(!is.na(k_vec) & (k_vec > 1L) & !(as.character(k_vec) %in% pre_ok))
  nw_icl <- if (n_miss >= 2L && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(64L, n_miss) else 1L
  icl_rows <- if (nw_icl > 1L && exists("plantmatics_par_lapply", mode = "function")) plantmatics_par_lapply(seq_along(k_vec), eval_icl_k, mc.cores = nw_icl, mc.preschedule = FALSE) else lapply(seq_along(k_vec), eval_icl_k)
  for (i in seq_along(k_vec)) { icl_vec[i] <- icl_rows[[i]][1L]; ent_vec[i] <- icl_rows[[i]][2L] }
  idx_1 <- match(1L, k_vec); icl_1 <- if (!is.na(idx_1) && is.finite(icl_vec[idx_1])) icl_vec[idx_1] else icl_vec[1L]
  data.frame(K = bic_table$K, ICL = round(icl_vec, 2), Delta_ICL_vs_Null = round(icl_vec - icl_1, 2), Classification_Entropy = round(ent_vec, 3), stringsAsFactors = FALSE)
}

.resolve_nested_null_model_r <- function(mn_alt, g_null) {
  if (is.null(mn_alt) || length(mn_alt) != 1L || is.na(mn_alt) || !nzchar(mn_alt)) return(NULL)
  mn_u <- toupper(trimws(as.character(mn_alt)))
  if (as.integer(g_null) >= 2L) return(mn_u)
  if (mn_u %in% c("E", "V")) return("E")
  if (mn_u %in% c("EII", "VII")) return("EII")
  if (mn_u %in% c("EEI", "VEI", "EVI", "VVI")) return("EEI")
  "EEE"
}

.fit_g_pair <- function(X_mat, g_null, g_alt, mn_null, mn_alt, has_mclust, fit_seed) {
  g_null <- as.integer(g_null); g_alt <- as.integer(g_alt)
  if (has_mclust) {
    n_m <- nrow(X_mat); ctrl_b <- mclust::emControl(itmax = c(180L, 180L), tol = c(1e-5, sqrt(.Machine$double.eps)))
    sub_b <- if (n_m > 1500L) sort(order(X_mat[, 1L])[unique(round(seq(1L, n_m, length.out = 1500L)))]) else NULL
    hc_b <- if (g_null >= 2L && ncol(X_mat) >= 2L) tryCatch({
      X_hc <- if (!is.null(sub_b)) X_mat[sub_b, , drop = FALSE] else X_mat
      mclust::hc(X_hc, modelName = mclust::mclust.options("hcModelName"), use = mclust::mclust.options("hcUse"))
    }, error = function(e) NULL) else NULL
    init_b <- if (!is.null(hc_b) && !is.null(sub_b)) list(hcPairs = hc_b, subset = sub_b) else if (!is.null(hc_b)) list(hcPairs = hc_b) else if (!is.null(sub_b)) list(subset = sub_b) else NULL
    fit_one <- function(G_v, mn_v) {
      set.seed(fit_seed); f <- tryCatch(mclust::Mclust(X_mat, G = G_v, modelNames = mn_v, control = ctrl_b, initialization = init_b, verbose = FALSE), error = function(e) NULL)
      if (is.null(f)) { set.seed(fit_seed); f <- tryCatch(mclust::Mclust(X_mat, G = G_v, modelNames = mn_v, prior = mclust::priorControl(), control = ctrl_b, initialization = init_b, verbose = FALSE), error = function(e) NULL) }
      f
    }
    f_alt <- fit_one(g_alt, mn_alt)
    if (!is.null(f_alt) && is.finite(as.numeric(f_alt$loglik[1L]))) {
      mn_lock <- .resolve_nested_null_model_r(f_alt$modelName, g_null)
      f_null <- fit_one(g_null, if (!is.null(mn_lock)) mn_lock else mn_null)
      if (!is.null(f_null) && is.finite(as.numeric(f_null$loglik[1L]))) return(list(fit_null = f_null, fit_alt = f_alt, ok = TRUE))
    }
    # Nested VVI/EEI fallback so G_null is guaranteed nested inside G_alt
    f_alt2 <- fit_one(g_alt, "VVI"); f_null2 <- fit_one(g_null, .resolve_nested_null_model_r("VVI", g_null))
    if (!is.null(f_null2) && !is.null(f_alt2) && is.finite(as.numeric(f_null2$loglik[1L])) && is.finite(as.numeric(f_alt2$loglik[1L]))) {
      return(list(fit_null = f_null2, fit_alt = f_alt2, ok = TRUE))
    }
  }
  if (exists("fit_gmm_em_pure", mode = "function")) {
    pe <- tryCatch(fit_gmm_em_pure(X_mat, max_k = max(g_null, g_alt), seed = fit_seed), error = function(e) NULL)
    if (!is.null(pe) && !is.null(pe$bic_table)) {
      ll1 <- as.numeric(pe$bic_table$LogLik[match(g_null, pe$bic_table$K)]); ll2 <- as.numeric(pe$bic_table$LogLik[match(g_alt, pe$bic_table$K)])
      if (is.finite(ll1) && is.finite(ll2)) {
        p_d <- ncol(X_mat); cov_x <- if (p_d == 1L) matrix(stats::var(as.numeric(X_mat)), 1L, 1L) else stats::cov(X_mat)
        f_null <- if (g_null == 1L) list(loglik = ll1, modelName = "pure_EM", parameters = list(pro = 1.0, mean = colMeans(X_mat), variance = list(sigma = cov_x))) else {
          set.seed(fit_seed); km <- tryCatch(stats::kmeans(X_mat, centers = g_null, nstart = 5L), error = function(e) NULL)
          mu_m <- if (!is.null(km)) t(km$centers) else matrix(rep(colMeans(X_mat), g_null), nrow = p_d, ncol = g_null)
          pro_v <- if (!is.null(km)) as.numeric(table(factor(km$cluster, levels = seq_len(g_null)))) / nrow(X_mat) else rep(1.0 / g_null, g_null)
          sig_arr <- array(0.0, dim = c(p_d, p_d, g_null)); for (kc in seq_len(g_null)) sig_arr[, , kc] <- cov_x
          list(loglik = ll1, modelName = "pure_EM", parameters = list(pro = pro_v, mean = mu_m, variance = list(sigma = sig_arr)))
        }
        return(list(fit_null = f_null, fit_alt = list(loglik = ll2, modelName = "pure_EM"), ok = TRUE))
      }
    }
  }
  list(fit_null = NULL, fit_alt = NULL, ok = FALSE)
}

run_gmm_pair_bootstrap_lrt <- function(X_core, g_null = 1L, g_alt = 2L, modelNames = NULL, B = 199L, seed = 42L, alpha = 0.05, coords_df = NULL) {
  if (as.integer(g_null) == 1L && !is.null(coords_df) && exists("run_spatial_msr_gmm_bootstrap_lrt_r", mode = "function")) {
    msr_res <- run_spatial_msr_gmm_bootstrap_lrt_r(X_core, coords_df, g_null = 1L, g_alt = g_alt, modelNames = modelNames, B = B, seed = seed, alpha = alpha)
    if (!is.null(msr_res)) return(msr_res)
  }
  seed_state <- .save_random_seed(); on.exit(.restore_random_seed(seed_state), add = TRUE)
  X_core <- as.matrix(X_core); storage.mode(X_core) <- "double"; n_c <- nrow(X_core); p_c <- ncol(X_core); B <- max(1L, as.integer(B))
  g_null <- max(1L, as.integer(g_null)); g_alt <- max(g_null + 1L, as.integer(g_alt))
  seed_base <- as.integer(if (!is.null(seed) && is.finite(seed)) seed else 42L)
  if (n_c < max(3L, g_alt + 1L) || p_c < 1L) return(list(lrt_stat = 0.0, p_value = 1.0, n_boot_valid = 0L, null_model = "None", alt_model = "None"))
  has_mclust <- .ensure_mclust_attached(); mn_use <- if (p_c == 1L) NULL else modelNames
  obs_pair <- .fit_g_pair(X_core, g_null, g_alt, mn_use, mn_use, has_mclust, seed_base)
  if (!isTRUE(obs_pair$ok)) return(list(lrt_stat = 0.0, p_value = 1.0, n_boot_valid = 0L, null_model = "None", alt_model = "None"))
  fit_null <- obs_pair$fit_null; fit_alt <- obs_pair$fit_alt
  obs_lrt <- max(0.0, 2.0 * (as.numeric(fit_alt$loglik) - as.numeric(fit_null$loglik)))
  pro_raw <- if (!is.null(fit_null$parameters$pro)) as.numeric(fit_null$parameters$pro) else rep(1.0 / g_null, g_null)
  if (length(pro_raw) != g_null || any(!is.finite(pro_raw)) || sum(pmax(pro_raw, 0.0)) <= 0.0) pro_raw <- rep(1.0 / g_null, g_null)
  pro_0 <- pmax(pro_raw, 0.0); pro_0 <- pro_0 / sum(pro_0)
  mean_raw <- fit_null$parameters$mean
  mu_mat <- if (!is.null(mean_raw) && length(as.numeric(mean_raw)) == p_c * g_null && all(is.finite(as.numeric(mean_raw)))) matrix(as.numeric(mean_raw), nrow = p_c, ncol = g_null) else matrix(rep(colMeans(X_core), g_null), nrow = p_c, ncol = g_null)
  sig_raw <- if (!is.null(fit_null$parameters$variance$sigma)) fit_null$parameters$variance$sigma else NULL
  sq_raw <- if (!is.null(fit_null$parameters$variance$sigmasq)) as.numeric(fit_null$parameters$variance$sigmasq) else NULL
  cov_fb <- if (p_c == 1L) matrix(max(stats::var(as.numeric(X_core)), 1e-6), 1L, 1L) else stats::cov(X_core); cov_fb <- 0.5 * (cov_fb + t(cov_fb))
  chol_list <- lapply(seq_len(g_null), function(k) {
    Sig_k <- if (!is.null(sig_raw) && length(dim(sig_raw)) == 3L && dim(sig_raw)[3L] >= k && identical(dim(sig_raw)[1:2], c(p_c, p_c))) matrix(as.numeric(sig_raw[, , k]), nrow = p_c, ncol = p_c)
    else if (!is.null(sig_raw) && is.matrix(sig_raw) && identical(dim(sig_raw), c(p_c, p_c))) matrix(as.numeric(sig_raw), nrow = p_c, ncol = p_c)
    else if (p_c == 1L && !is.null(sq_raw) && length(sq_raw) >= 1L) matrix(as.numeric(sq_raw[min(k, length(sq_raw))]), 1L, 1L) else cov_fb
    if (any(!is.finite(Sig_k))) Sig_k <- cov_fb; Sig_k <- 0.5 * (Sig_k + t(Sig_k))
    tryCatch(chol(Sig_k + diag(1e-8, p_c)), error = function(e) tryCatch(chol(cov_fb + diag(1e-4, p_c)), error = function(e2) diag(1.0, p_c)))
  })
  mn_boot_null <- if (!is.null(fit_null$modelName) && nzchar(fit_null$modelName) && !identical(fit_null$modelName, "pure_EM")) fit_null$modelName else mn_use
  mn_boot_alt <- if (!is.null(fit_alt$modelName) && nzchar(fit_alt$modelName) && !identical(fit_alt$modelName, "pure_EM")) fit_alt$modelName else mn_use
  boot_worker <- function(b) {
    b_seed <- seed_base + as.integer(b); set.seed(b_seed)
    if (g_null == 1L) X_b <- sweep(matrix(stats::rnorm(n_c * p_c), nrow = n_c, ncol = p_c) %*% chol_list[[1L]], 2L, mu_mat[, 1L], "+") else {
      comp_b <- sample.int(g_null, size = n_c, replace = TRUE, prob = pro_0); X_b <- matrix(0.0, nrow = n_c, ncol = p_c)
      for (k in seq_len(g_null)) { ik <- which(comp_b == k); if (length(ik) > 0L) X_b[ik, ] <- sweep(matrix(stats::rnorm(length(ik) * p_c), nrow = length(ik), ncol = p_c) %*% chol_list[[k]], 2L, mu_mat[, k], "+") }
    }
    bp <- tryCatch(.fit_g_pair(X_b, g_null, g_alt, mn_boot_null, mn_boot_alt, has_mclust, b_seed), error = function(e) list(ok = FALSE))
    if (!isTRUE(bp$ok)) return(NA_real_)
    ll1 <- as.numeric(bp$fit_null$loglik); ll2 <- as.numeric(bp$fit_alt$loglik)
    if (!is.finite(ll1) || !is.finite(ll2)) NA_real_ else max(0.0, 2.0 * (ll2 - ll1))
  }
  # Exact Besag-Clifford seeded wave curtain stopping (and faster curtains in exploratory_fast mode)
  stat_mode <- tolower(trimws(Sys.getenv("PLANTMATICS_STAT_MODE", unset = "publication_exact")))
  is_fast_mode <- identical(stat_mode, "exploratory_fast")
  waves <- if (is_fast_mode) unique(c(min(B, 15L), min(B, 29L), B)) else unique(c(min(B, 29L), min(B, 79L), B))
  stop_exc <- if (is.finite(alpha) && alpha > 0.0 && alpha < 1.0 && B >= 30L) as.integer(ceiling(alpha * (B + 1.0))) - 1L else Inf
  lrt_boot <- numeric(0); b_prev <- 0L
  for (b_end in waves) {
    if (b_end <= b_prev) next
    b_seq <- seq.int(b_prev + 1L, b_end)
    w_res <- if (exists("plantmatics_par_lapply", mode = "function")) plantmatics_par_lapply(b_seq, boot_worker, mc.cores = if (exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(64L, length(b_seq)) else 1L, mc.preschedule = FALSE) else lapply(b_seq, boot_worker)
    lrt_boot <- c(lrt_boot, as.numeric(unlist(w_res))); b_prev <- b_end
    n_exc <- sum(lrt_boot >= obs_lrt, na.rm = TRUE)
    if (n_exc >= stop_exc || (is_fast_mode && b_end >= 29L && n_exc == 0L)) break
  }
  n_valid <- sum(is.finite(lrt_boot))
  boot_p <- if (n_valid > 0L) (1.0 + sum(lrt_boot >= obs_lrt, na.rm = TRUE)) / (n_valid + 1.0) else 1.0
  list(lrt_stat = round(obs_lrt, 3), p_value = round(boot_p, 4), n_boot_valid = as.integer(n_valid), null_model = as.character(fit_null$modelName), alt_model = as.character(fit_alt$modelName))
}

.refit_gmm_stepped <- function(X_core, X_pcs, k_sup, modelNames, seed) {
  seed_state <- .save_random_seed(); on.exit(.restore_random_seed(seed_state), add = TRUE)
  seed_i <- as.integer(if (!is.null(seed) && is.finite(seed)) seed else 42L)
  n_ev <- nrow(X_pcs); k_int <- max(1L, as.integer(k_sup))
  if (.ensure_mclust_attached()) {
    n_sc <- nrow(X_core); ctrl_s <- mclust::emControl(itmax = c(180L, 180L), tol = c(1e-5, sqrt(.Machine$double.eps)))
    init_s <- if (n_sc > 1500L) list(subset = sort(order(X_core[, 1L])[unique(round(seq(1L, n_sc, length.out = 1500L)))])) else NULL
    set.seed(seed_i); fit_s <- tryCatch(mclust::Mclust(X_core, G = k_int, modelNames = modelNames, control = ctrl_s, initialization = init_s, verbose = FALSE), error = function(e) NULL)
    if (is.null(fit_s) && !is.null(modelNames)) { set.seed(seed_i); fit_s <- tryCatch(mclust::Mclust(X_core, G = k_int, modelNames = NULL, prior = mclust::priorControl(), control = ctrl_s, initialization = init_s, verbose = FALSE), error = function(e) NULL) }
    if (!is.null(fit_s)) {
      pr_s <- stats::predict(fit_s, newdata = X_pcs); z_s <- matrix(as.numeric(pr_s$z), nrow = n_ev, ncol = k_int)
      return(list(cls = as.integer(pr_s$classification), unc = if (!is.null(pr_s$uncertainty)) as.numeric(pr_s$uncertainty) else 1.0 - apply(z_s, 1L, max), z = z_s))
    }
  }
  if (exists("fit_gmm_em_pure", mode = "function")) {
    pe_s <- tryCatch(fit_gmm_em_pure(X_core, max_k = k_int, X_eval = X_pcs, seed = seed_i), error = function(e) NULL)
    if (!is.null(pe_s) && !is.null(pe_s$best) && identical(as.integer(pe_s$best$k), k_int) && !is.null(pe_s$best$z) && nrow(pe_s$best$z) == n_ev && ncol(pe_s$best$z) == k_int) {
      return(list(cls = as.integer(pe_s$best$classification), unc = as.numeric(pe_s$best$uncertainty), z = as.matrix(pe_s$best$z)))
    }
  }
  set.seed(seed_i); km <- tryCatch(stats::kmeans(X_core, centers = k_int, nstart = 5L), error = function(e) NULL)
  if (!is.null(km) && !is.null(km$centers)) {
    d2 <- matrix(vapply(seq_len(k_int), function(j) rowSums(sweep(X_pcs, 2L, km$centers[j, ], "-")^2), numeric(n_ev)), nrow = n_ev, ncol = k_int)
    w <- exp(-0.5 * sweep(d2, 1L, apply(d2, 1L, min), "-")); rs <- rowSums(w); rs[!is.finite(rs) | rs <= 0.0] <- 1.0
    z_km <- w / rs
    return(list(cls = apply(d2, 1L, which.min), unc = 1.0 - apply(z_km, 1L, max), z = z_km))
  }
  z_fb <- matrix(0.0, nrow = n_ev, ncol = k_int); z_fb[, 1L] <- 1.0
  list(cls = rep(1L, n_ev), unc = rep(0.0, n_ev), z = z_fb)
}

apply_gmm_icl_bootstrap_gate <- function(X_core, X_pcs, bic_table, best_k, best_name, cls_sub, unc_sub,
                                         modelNames = NULL, pure_res = NULL, is_intra_gmm = FALSE, seed = 42L,
                                         z_eval_mat = NULL, k_entropies = attr(bic_table, "k_entropies"),
                                         student_t_res = NULL, coords_df = NULL) {
  icl_prof <- compute_gmm_icl_profile(X_core, bic_table, modelNames = modelNames, pure_res = pure_res, seed = seed, k_entropies = k_entropies)
  bic_table$ICL <- icl_prof$ICL; bic_table$Delta_ICL_vs_Null <- icl_prof$Delta_ICL_vs_Null
  bic_table$Boot_LRT_Stat_K1_vs_K2 <- NA_real_; bic_table$Boot_LRT_P_K1_vs_K2 <- NA_real_
  bic_table$Boot_LRT_Stat_prev <- NA_real_; bic_table$Boot_LRT_P_prev <- NA_real_
  has_st <- is.list(student_t_res) && isTRUE(student_t_res$ok) && is.finite(suppressWarnings(as.numeric(student_t_res$student_t_2dbic)))
  st_k <- if (has_st) as.integer(student_t_res$student_t_gmm_k) else NA_integer_
  st_bic <- if (has_st) as.numeric(student_t_res$student_t_2dbic) else NA_real_
  st_prev_map <- if (has_st && !is.null(student_t_res$delta_bic_prev_by_k)) student_t_res$delta_bic_prev_by_k else NULL
  if (has_st) { bic_table$student_t_gmm_k <- st_k; bic_table$student_t_2dbic <- round(st_bic, 3) }
  boot_b_env <- suppressWarnings(as.integer(Sys.getenv("PLANTMATICS_GMM_BOOT_B", unset = "")))
  stat_mode_g <- tolower(trimws(Sys.getenv("PLANTMATICS_STAT_MODE", unset = "publication_exact")))
  boot_b_def <- if (identical(stat_mode_g, "exploratory_fast")) 49L else 199L
  boot_b_eff <- if (is.finite(boot_b_env) && boot_b_env >= 9L) as.integer(boot_b_env) else boot_b_def
  boot_p <- NA_real_; msr_boot_p <- NA_real_; did_icl_collapse <- FALSE
  nu1_v <- if (has_st && !is.null(student_t_res$nu1) && is.finite(student_t_res$nu1)) as.numeric(student_t_res$nu1) else 60.0
  st_veto_k1 <- has_st && (st_k <= 1L) && (nu1_v < 20.0)
  k_ge2_pre <- which(bic_table$K >= 2L & is.finite(bic_table$Delta_ICL_vs_Null))
  delta_icl_peak_pre <- if (length(k_ge2_pre) > 0L) max(as.numeric(bic_table$Delta_ICL_vs_Null[k_ge2_pre]), na.rm = TRUE) else NA_real_
  can_pass_k12_alg <- (best_k >= 2L) && !isTRUE(st_veto_k1) && ((is.finite(delta_icl_peak_pre) && delta_icl_peak_pre > 0.0) || (has_st && (st_k >= 2L) && (st_bic >= 10.0)))
  idx_1 <- match(1L, bic_table$K); idx_2 <- match(2L, bic_table$K)
  if (isTRUE(can_pass_k12_alg) && !is.na(idx_1) && !is.na(idx_2) && is.finite(bic_table$BIC[idx_1]) && is.finite(bic_table$BIC[idx_2])) {
    b12 <- run_gmm_pair_bootstrap_lrt(X_core, g_null = 1L, g_alt = 2L, modelNames = modelNames, B = boot_b_eff, seed = seed, coords_df = if (isTRUE(is_intra_gmm)) coords_df else NULL); boot_p <- b12$p_value
    if (identical(b12$boot_method, "spatial_msr_gaussian_field")) msr_boot_p <- boot_p
    bic_table$Boot_LRT_Stat_K1_vs_K2[c(idx_1, idx_2)] <- c(0.0, b12$lrt_stat); bic_table$Boot_LRT_P_K1_vs_K2[c(idx_1, idx_2)] <- c(1.0, boot_p)
    bic_table$Boot_LRT_Stat_prev[idx_2] <- b12$lrt_stat; bic_table$Boot_LRT_P_prev[idx_2] <- boot_p
  }
  # Unified parity across intraspecific and interspecific modes: enforce (Delta_ICL > 0 & bp < 0.05) and Student-t unimodal veto
  fails_k12_gate <- function(delta_icl, bp) {
    if (!(is.finite(bp) && bp < 0.05) || isTRUE(st_veto_k1)) return(TRUE)
    if (has_st && (st_k >= 2L) && (st_bic >= 10.0)) return(FALSE)
    !(is.finite(delta_icl) && (delta_icl > 0.0))
  }
  fails_step_gate <- function(delta_icl, bp, k_seq) {
    if (!(is.finite(bp) && bp < 0.05) || isTRUE(st_veto_k1)) return(TRUE)
    if (is.finite(delta_icl) && (delta_icl > 0.0)) return(FALSE)
    st_step <- if (!is.null(st_prev_map) && (as.character(k_seq) %in% names(st_prev_map))) suppressWarnings(as.numeric(st_prev_map[[as.character(k_seq)]])) else if (has_st && !is.null(student_t_res$delta_bic_prev) && identical(st_k, as.integer(k_seq))) suppressWarnings(as.numeric(student_t_res$delta_bic_prev)) else NA_real_
    !(has_st && (st_k >= as.integer(k_seq)) && is.finite(st_step) && (st_step >= 6.0))
  }
  if (best_k >= 2L) {
    delta_icl_peak <- delta_icl_peak_pre; bp_eff <- boot_p
    if (isTRUE(can_pass_k12_alg) && best_k >= 3L && is.finite(delta_icl_peak) && delta_icl_peak > 0.0 && (!is.finite(bp_eff) || bp_eff >= 0.05)) {
      b1k <- run_gmm_pair_bootstrap_lrt(X_core, g_null = 1L, g_alt = best_k, modelNames = modelNames, B = boot_b_eff, seed = seed, coords_df = if (isTRUE(is_intra_gmm)) coords_df else NULL)
      if (is.finite(b1k$p_value)) { bp_eff <- min(bp_eff, b1k$p_value, na.rm = TRUE); if (identical(b1k$boot_method, "spatial_msr_gaussian_field")) msr_boot_p <- if (is.finite(msr_boot_p)) min(msr_boot_p, b1k$p_value) else b1k$p_value }
    }
    if (!isTRUE(can_pass_k12_alg) || fails_k12_gate(delta_icl_peak, bp_eff)) {
      message(sprintf("[Model Selection Gate] Collapsed GMM K=%d -> K=1 (Max_Delta_ICL_K>=2=%.2f, Boot_LRT_p=%.4f, StudentT_K=%s, 2dBIC_t=%s).",
                      as.integer(best_k), delta_icl_peak, as.numeric(bp_eff), as.character(st_k), as.character(round(st_bic, 2))))
      best_k <- 1L; cls_sub <- rep(1L, nrow(X_pcs)); unc_sub <- rep(0.0, nrow(X_pcs))
      z_eval_mat <- matrix(1.0, nrow = nrow(X_pcs), ncol = 1L)
      best_name <- paste0(best_name, "_ICLBootCollapsed"); did_icl_collapse <- TRUE
    }
  }
  if (!did_icl_collapse && best_k > 2L) {
    k_orig <- as.integer(best_k); k_sup <- 2L; chain_ok <- TRUE
    for (k_seq in seq.int(3L, k_orig)) {
      rk <- match(k_seq, bic_table$K); rp <- match(k_seq - 1L, bic_table$K)
      if (is.na(rk) || is.na(rp) || !is.finite(bic_table$BIC[rk]) || !is.finite(bic_table$BIC[rp])) { chain_ok <- FALSE; next }
      delta_icl_prev <- as.numeric(bic_table$ICL[rk]) - as.numeric(bic_table$ICL[rp])
      if (fails_step_gate(delta_icl_prev, 0.001, k_seq)) { chain_ok <- FALSE; break }
      b_seq <- run_gmm_pair_bootstrap_lrt(X_core, g_null = k_seq - 1L, g_alt = k_seq, modelNames = modelNames, B = boot_b_eff, seed = seed)
      bic_table$Boot_LRT_Stat_prev[rk] <- b_seq$lrt_stat; bic_table$Boot_LRT_P_prev[rk] <- b_seq$p_value
      if (chain_ok && !fails_step_gate(delta_icl_prev, b_seq$p_value, k_seq)) k_sup <- k_seq else { chain_ok <- FALSE; break }
    }
    if (k_sup < k_orig) {
      message(sprintf("[Model Selection Gate] Sequential bootstrap LRT stepped GMM K=%d -> K=%d.", k_orig, k_sup))
      best_k <- as.integer(k_sup); best_name <- paste0(best_name, "_SeqBootStepped")
      rf <- .refit_gmm_stepped(X_core, X_pcs, k_sup, modelNames, seed); cls_sub <- rf$cls; unc_sub <- rf$unc; z_eval_mat <- rf$z
    }
  }
  list(bic_table = bic_table, best_k = best_k, best_name = best_name, cls_sub = cls_sub, unc_sub = unc_sub, did_icl_collapse = did_icl_collapse, z_eval_mat = z_eval_mat, msr_boot_p = msr_boot_p)
}
