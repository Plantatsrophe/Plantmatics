if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/morphometrics/gmm_cda/step04_allometry_merger_utils.R
# Step 04 Config, Calibration Gating, EM Fallback, Trait Mergers & Batch Audit
# ==============================================================================

load_step04_morphometrics_config <- function(cfg_path = "config/config.yaml") {
  out <- list(correct_allometry = "auto", allometry_r2_threshold = 0.10, num_pcs = 5L, max_k = 8L, random_seed = 42L)
  e1 <- Sys.getenv("PLANTMATICS_CONFIG_PATH", unset = ""); e2 <- Sys.getenv("PLANTMATICS_CONFIG_PATH", unset = "")
  eff_cfg <- if (!is.null(cfg_path) && length(cfg_path) >= 1L && !is.na(cfg_path[1L]) && nzchar(as.character(cfg_path[1L]))) as.character(cfg_path[1L]) else if (nzchar(e1)) e1 else if (nzchar(e2)) e2 else "config/config.yaml"
  if (!nzchar(eff_cfg) || !file.exists(eff_cfg)) return(out)
  m_map <- NULL
  if (requireNamespace("yaml", quietly = TRUE)) { raw_y <- tryCatch(yaml::read_yaml(eff_cfg), error = function(e) NULL); if (is.list(raw_y) && is.list(raw_y$morphometrics)) m_map <- raw_y$morphometrics }
  if (is.null(m_map)) {
    lines <- tryCatch(readLines(eff_cfg, warn = FALSE, encoding = "UTF-8"), error = function(e) character(0))
    m_map <- list(); in_m <- FALSE; m_ind <- NA_integer_; sub_ind <- NA_integer_
    for (ln in lines) {
      if (grepl("^[[:space:]]*(#|$)", ln)) next
      cln <- sub("[[:space:]]+#.*$", "", ln); if (!grepl("^[[:space:]]*[A-Za-z0-9_]+:", cln)) next
      ind <- nchar(sub("^([[:space:]]*).*$", "\\1", cln))
      if (ind == 0L) { if (trimws(sub(":.*$", "", cln)) == "morphometrics") { in_m <- TRUE; next }; if (in_m) break else next }
      if (!in_m) next; if (is.na(m_ind)) m_ind <- ind; if (!is.na(sub_ind) && ind > sub_ind) next else sub_ind <- NA_integer_
      key <- trimws(sub(":.*$", "", cln)); rest <- trimws(sub("^[^:]+:", "", cln)); if (!nzchar(rest)) { sub_ind <- ind; next }
      if (ind == m_ind) { if (grepl("^[\"'].*[\"']$", rest)) rest <- substr(rest, 2L, nchar(rest) - 1L); m_map[[key]] <- rest }
    }
  }
  if (!is.null(m_map$correct_allometry) && length(m_map$correct_allometry) >= 1L) {
    ca <- m_map$correct_allometry[1L]
    out$correct_allometry <- if (is.logical(ca)) (if (isTRUE(ca)) "true" else "false") else { s <- tolower(trimws(as.character(ca))); if (nzchar(s)) s else out$correct_allometry }
  }
  r2_v <- suppressWarnings(as.numeric(m_map$allometry_r2_threshold[1L])); if (length(r2_v) == 1L && is.finite(r2_v) && r2_v >= 0.0 && r2_v <= 1.0) out$allometry_r2_threshold <- as.numeric(r2_v)
  np_v <- suppressWarnings(as.integer(round(as.numeric(m_map$num_pcs[1L])))); if (length(np_v) == 1L && is.finite(np_v) && np_v >= 2L) out$num_pcs <- np_v
  mk_v <- suppressWarnings(as.integer(round(as.numeric(m_map$max_k[1L])))); if (length(mk_v) == 1L && is.finite(mk_v) && mk_v >= 2L) out$max_k <- mk_v
  rs_raw <- if (!is.null(m_map$random_seed)) m_map$random_seed else m_map$seed
  rs_v <- suppressWarnings(as.integer(round(as.numeric(rs_raw[1L])))); if (length(rs_v) == 1L && is.finite(rs_v)) out$random_seed <- rs_v
  out
}

is_step04_calibrated_mm <- function(df) {
  if (is.null(df) || !is.data.frame(df) || nrow(df) == 0L) return(logical(0))
  n <- nrow(df); has_cal <- "is_calibrated_mm" %in% names(df); has_ss <- "scale_source" %in% names(df)
  if (!has_cal && !has_ss) return(rep(TRUE, n))
  cal_ok <- if (has_cal) {
    raw_c <- df$is_calibrated_mm
    if (is.character(raw_c) || is.factor(raw_c)) tolower(trimws(as.character(raw_c))) %in% c("true", "t", "1", "1.0", "yes") else (!is.na(raw_c) & as.logical(raw_c))
  } else rep(TRUE, n)
  if (has_ss) { ss <- tolower(trimws(as.character(df$scale_source))); ss[is.na(ss)] <- ""; cal_ok <- cal_ok & !(ss %in% c("mp_estimated", "predicted_from_megapixels", "uncalibrated", "tick_lattice_unboxed")) }
  as.logical(cal_ok)
}

.parse_step04_cli_fallback <- function(raw_args, defaults) {
  opts <- defaults; if (length(raw_args) == 0L) return(opts)
  expanded <- unlist(lapply(as.character(raw_args), function(tok) if (grepl("^--[A-Za-z0-9_-]+=", tok)) { eq <- regexpr("=", tok, fixed = TRUE)[1L]; c(substr(tok, 1L, eq - 1L), substr(tok, eq + 1L, nchar(tok))) } else tok), use.names = FALSE)
  str_map <- c("-v"="vouchers", "--vouchers"="vouchers", "-e"="harmonics", "--harmonics"="harmonics", "-m"="reproductive", "--reproductive"="reproductive", "--correct-allometry"="correct_allometry", "--allometry-report"="allometry_report", "--allometry-pairwise"="allometry_pairwise", "--allometry-plot"="allometry_plot", "-f"="output_flags", "--output-flags"="output_flags", "-p"="output_plot", "--output-plot"="output_plot", "-r"="output_report", "--output-report"="output_report", "-b"="output_batch_audit", "--output-batch-audit"="output_batch_audit", "--focal-taxon"="focal_taxon")
  int_map <- c("-k"="max_k", "--max-k"="max_k", "-d"="num_pcs", "--num-pcs"="num_pcs", "--permutations"="permutations", "--seed"="seed")
  bool_map <- c("--outline-only"="outline_only", "--use-clustvarsel"="use_clustvarsel", "--intraspecific-mode"="intraspecific_mode")
  i <- 1L; n <- length(expanded)
  while (i <= n) {
    a <- expanded[i]; nxt <- if (i < n) expanded[i + 1L] else ""
    if (a %in% names(bool_map)) { opts[[bool_map[[a]]]] <- TRUE; i <- i + 1L } else if (a %in% names(str_map) && i < n) { opts[[str_map[[a]]]] <- nxt; i <- i + 2L } else if (a %in% names(int_map) && i < n) { opts[[int_map[[a]]]] <- as.integer(nxt); i <- i + 2L } else i <- i + 1L
  }
  opts
}

.compute_exact_mclust_params <- function(K_vec, p_dim, bic_mat = NULL, default_model = "VVI", explicit_n_params = NULL) {
  K_int <- pmax(1L, as.integer(K_vec)); p <- max(1L, as.integer(p_dim))
  if (!is.null(explicit_n_params) && length(explicit_n_params) == length(K_int) && all(is.finite(explicit_n_params))) return(as.numeric(explicit_n_params))
  row_models <- rep(sub("(_RidgelineMerged|_ICLBootCollapsed|_SeqBootStepped)+$", "", as.character(default_model)[1L]), length(K_int))
  if (!is.null(bic_mat) && is.matrix(bic_mat) && !is.null(colnames(bic_mat))) {
    for (idx in seq_along(K_int)) if (as.character(K_int[idx]) %in% rownames(bic_mat)) { rv <- suppressWarnings(as.numeric(bic_mat[as.character(K_int[idx]), ])); if (any(is.finite(rv))) row_models[idx] <- colnames(bic_mat)[which.max(ifelse(is.finite(rv), rv, -Inf))] }
  }
  has_mclust <- requireNamespace("mclust", quietly = TRUE)
  vapply(seq_along(K_int), function(idx) {
    G <- K_int[idx]; mn <- toupper(trimws(row_models[idx]))
    if (has_mclust) { np_m <- tryCatch(as.numeric(mclust::nMclustParams(modelName = mn, d = p, G = G)), error = function(e) NA_real_); if (is.finite(np_m) && np_m >= 1.0) return(np_m) }
    cov_p <- switch(mn, "E"=1.0, "V"=as.numeric(G), "EII"=1.0, "VII"=as.numeric(G), "EEI"=as.numeric(p), "VEI"=as.numeric(G+p-1L),
                    "EVI"=as.numeric(1L+G*(p-1L)), "VVI"=as.numeric(G*p), "EEE"=as.numeric(p*(p+1L)/2.0), "VVE"=as.numeric(G+p-1L+p*(p-1L)/2.0),
                    "VVV"=as.numeric(G*p*(p+1L)/2.0), "FULL_COVARIANCE_EM"=as.numeric(G*p*(p+1L)/2.0), as.numeric(G*p))
    (G - 1.0) + G * p + cov_p
  }, numeric(1))
}

fit_gmm_em_pure <- function(X, max_k = 8, tol = 1e-5, max_iter = 150, X_eval = NULL, seed = 42L) {
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE); old_seed <- if (had_seed) get(".Random.seed", envir = .GlobalEnv, inherits = FALSE) else NULL
  on.exit({ if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv) else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv) }, add = TRUE)
  if (is.null(X_eval)) X_eval <- X
  N <- nrow(X); p <- ncol(X); best_bic <- -Inf; best_model <- NULL; base_seed <- as.integer(if (!is.null(seed) && is.finite(seed)) seed else 42L)
  bic_table <- data.frame(K = seq_len(max_k), LogLik = NA_real_, n_params = NA_integer_, BIC = NA_real_)
  fit_k_em <- function(k) {
    set.seed(base_seed + k)
    if (k == 1L) { mu <- matrix(colMeans(X), nrow = 1L); sigma <- list(stats::cov(X) + diag(1e-6, p)); pi_k <- c(1.0) } else {
      km <- stats::kmeans(X, centers = k, nstart = 10L, iter.max = 30L); mu <- km$centers; pi_k <- as.vector(table(factor(km$cluster, levels = seq_len(k)))) / N
      sigma <- lapply(seq_len(k), function(c) { sx <- X[km$cluster == c, , drop = FALSE]; if (nrow(sx) > p) stats::cov(sx) + diag(1e-5, p) else diag(1e-2, p) })
    }
    loglik_old <- -Inf; resp <- matrix(0, nrow = N, ncol = k)
    for (iter in seq_len(max_iter)) {
      log_dens <- matrix(0, nrow = N, ncol = k)
      for (c in seq_len(k)) { dx <- t(t(X) - mu[c, ]); si <- tryCatch(solve(sigma[[c]]), error = function(e) diag(1 / diag(sigma[[c]]))); log_dens[, c] <- log(max(pi_k[c], 1e-12)) - 0.5 * (p * log(2 * pi) + log(max(det(sigma[[c]]), 1e-12)) + rowSums((dx %*% si) * dx)) }
      max_l <- apply(log_dens, 1L, max); lse <- max_l + log(rowSums(exp(log_dens - max_l))); resp <- exp(log_dens - lse); loglik <- sum(lse)
      if (abs(loglik - loglik_old) < tol) break
      loglik_old <- loglik; N_k <- colSums(resp); pi_k <- N_k / N
      for (c in seq_len(k)) if (N_k[c] > 1e-6) { mu[c, ] <- colSums(resp[, c] * X) / N_k[c]; dx <- t(t(X) - mu[c, ]); sigma[[c]] <- (t(dx) %*% (resp[, c] * dx)) / N_k[c] + diag(1e-5, p) }
    }
    n_params <- (k - 1L) + k * p + k * (p * (p + 1L) / 2); bic_val <- 2 * loglik - n_params * log(N)
    list(k = k, loglik = loglik, n_params = n_params, bic_val = bic_val, mu = mu, sigma = sigma, pi_k = pi_k)
  }
  n_w_em <- if (max_k >= 2L && N >= 60L && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(64L, max_k) else 1L
  em_res <- if (n_w_em > 1L && exists("plantmatics_par_lapply", mode = "function")) plantmatics_par_lapply(seq_len(max_k), fit_k_em, mc.cores = n_w_em, mc.preschedule = FALSE) else lapply(seq_len(max_k), fit_k_em)
  best_el <- NULL
  for (el in em_res) {
    bic_table$LogLik[el$k] <- round(el$loglik, 2); bic_table$n_params[el$k] <- el$n_params; bic_table$BIC[el$k] <- round(el$bic_val, 2)
    if (is.finite(el$bic_val) && el$bic_val > best_bic) { best_bic <- el$bic_val; best_el <- el }
  }
  if (!is.null(best_el)) {
    k_b <- best_el$k; ld_ev <- matrix(0, nrow = nrow(X_eval), ncol = k_b)
    for (c in seq_len(k_b)) { dx_e <- t(t(X_eval) - best_el$mu[c, ]); si_e <- tryCatch(solve(best_el$sigma[[c]]), error = function(e) diag(1 / diag(best_el$sigma[[c]]))); ld_ev[, c] <- log(max(best_el$pi_k[c], 1e-12)) - 0.5 * (p * log(2 * pi) + log(max(det(best_el$sigma[[c]]), 1e-12)) + rowSums((dx_e %*% si_e) * dx_e)) }
    ml_e <- apply(ld_ev, 1L, max); resp_ev <- exp(ld_ev - (ml_e + log(rowSums(exp(ld_ev - ml_e)))))
    best_model <- list(k = k_b, classification = apply(resp_ev, 1L, which.max), uncertainty = 1 - apply(resp_ev, 1L, max), z = resp_ev, bic = best_el$bic_val)
  }
  list(best = best_model, bic_table = bic_table)
}

.backfill_cols_by_individual <- function(agg_df, src_pid, src_cat, cols, single_cat, idx_pid, idx_cat, as_num = FALSE) {
  for (cl in cols) {
    cur <- if (cl %in% names(agg_df)) (if (as_num) suppressWarnings(as.numeric(agg_df[[cl]])) else agg_df[[cl]]) else rep(if (as_num) NA_real_ else NA, nrow(agg_df))
    if (!is.null(src_pid)) { hit_p <- is.na(cur) & !is.na(idx_pid); if (any(hit_p)) cur[hit_p] <- src_pid[[cl]][idx_pid[hit_p]] }
    hit_c <- is.na(cur) & !is.na(idx_cat) & single_cat; if (any(hit_c)) cur[hit_c] <- src_cat[[cl]][idx_cat[hit_c]]
    agg_df[[cl]] <- cur
  }
  agg_df
}

.resolve_ind_join_keys <- function(agg_df, src_df) {
  src_df$catalogNumber <- as.character(src_df$catalogNumber); agg_df$catalogNumber <- as.character(agg_df$catalogNumber)
  has_pid <- ("plant_individual_id" %in% names(src_df)) && ("plant_individual_id" %in% names(agg_df))
  pid_clean <- function(v) { p <- ifelse(is.na(v), 0L, suppressWarnings(as.integer(v))); p[is.na(p)] <- 0L; p }
  if (!has_pid) return(list(has_pid = FALSE, spid = NULL, apid = NULL, single_cat = rep(TRUE, nrow(agg_df))))
  spid <- pid_clean(src_df$plant_individual_id); apid <- pid_clean(agg_df$plant_individual_id)
  n_pids <- tapply(spid, src_df$catalogNumber, function(z) length(unique(z)))
  list(has_pid = TRUE, spid = spid, apid = apid, single_cat = !(agg_df$catalogNumber %in% names(n_pids[n_pids > 1L])))
}

merge_manifest_petiole_traits_by_individual <- function(agg_df, man_cand) {
  if (is.null(agg_df) || nrow(agg_df) == 0L || is.null(man_cand) || !nzchar(man_cand) || !file.exists(man_cand)) return(agg_df)
  mm_cols <- c("petiole_length_mm", "blade_length_mm", "lamina_trace_length_mm"); arch_med_cols <- c("base_angle_deg", "apex_angle_deg", "lamina_curvature", "basal_cordate_index", "margin_serration_index", "margin_tooth_acuteness", "terminal_lobe_area_frac")
  phot_cols <- c("blade_cie_l_norm", "blade_cie_l_sd", "blade_cie_l_q85_sheet_delta", "blade_cie_l_sheet_delta", "basal_zone_cie_l_delta", "blade_cie_a_delta", "blade_cie_b_delta", "blade_cie_a_browning_delta", "blade_cie_b_yellowing_delta")
  target_pcols <- c(mm_cols, "petiole_to_blade_ratio", arch_med_cols, phot_cols, "abaxial_cie_l_sheet_delta", "abaxial_leaf_fraction")
  need_cols <- target_pcols[vapply(target_pcols, function(cl) !(cl %in% names(agg_df)) || any(is.na(agg_df[[cl]])), logical(1))]; if (length(need_cols) == 0L) return(agg_df)
  man_df <- tryCatch(utils::read.csv(man_cand, stringsAsFactors = FALSE), error = function(e) NULL); if (is.null(man_df) || nrow(man_df) == 0L || !("catalogNumber" %in% names(man_df))) return(agg_df)
  if ("efa_qc_pass" %in% names(man_df)) {
    eq_m <- tolower(trimws(as.character(man_df$efa_qc_pass)))
    man_df <- man_df[is.na(eq_m) | !(eq_m %in% c("0", "0.0", "false", "f", "no")), , drop = FALSE]
    if (nrow(man_df) == 0L) return(agg_df)
  }
  has_abax_flag <- "is_abaxial_pressed_leaf" %in% names(man_df)
  p_cols <- intersect(setdiff(target_pcols, c("abaxial_cie_l_sheet_delta", "abaxial_leaf_fraction")), names(man_df))
  if ("abaxial_cie_l_sheet_delta" %in% names(man_df) || (has_abax_flag && ("blade_cie_l_sheet_delta" %in% names(man_df)))) p_cols <- c(p_cols, "abaxial_cie_l_sheet_delta")
  if ("abaxial_leaf_fraction" %in% names(man_df) || has_abax_flag) p_cols <- c(p_cols, "abaxial_leaf_fraction")
  p_cols <- intersect(unique(p_cols), need_cols); if (length(p_cols) == 0L) return(agg_df)
  cal_m <- is_step04_calibrated_mm(man_df)
  for (mc in intersect(mm_cols, names(man_df))) { mv <- suppressWarnings(as.numeric(man_df[[mc]])); mv[!cal_m] <- NA_real_; man_df[[mc]] <- mv }
  if ("leaf_zone" %in% names(man_df)) {
    lz_low <- tolower(trimws(as.character(man_df$leaf_zone))); lz_low[is.na(lz_low) | !nzchar(lz_low)] <- "basal"
    is_basal_primary <- lz_low != "cauline"
    if (any(is_basal_primary)) {
      mp_tmp <- if ("plant_individual_id" %in% names(man_df)) ifelse(is.na(man_df$plant_individual_id), 0L, suppressWarnings(as.integer(man_df$plant_individual_id))) else rep(0L, nrow(man_df))
      mp_tmp[is.na(mp_tmp)] <- 0L; grp_k <- if ("plant_individual_id" %in% names(man_df)) paste0(man_df$catalogNumber, "__", mp_tmp) else as.character(man_df$catalogNumber)
      has_basal_grp <- tapply(is_basal_primary, grp_k, any); man_df <- man_df[which(is_basal_primary | !has_basal_grp[grp_k]), , drop = FALSE]
    }
    lz_post <- tolower(trimws(as.character(man_df$leaf_zone)))
    for (pc_z in intersect(c("petiole_length_mm", "petiole_to_blade_ratio"), names(man_df))) {
      vp_z <- suppressWarnings(as.numeric(man_df[[pc_z]])); vp_z[(lz_post == "cauline") | (is.finite(vp_z) & vp_z <= 0.0)] <- NA_real_; man_df[[pc_z]] <- vp_z
    }
  } else {
    for (pc_z in intersect(c("petiole_length_mm", "petiole_to_blade_ratio"), names(man_df))) {
      vp_z <- suppressWarnings(as.numeric(man_df[[pc_z]])); vp_z[is.finite(vp_z) & vp_z <= 0.0] <- NA_real_; man_df[[pc_z]] <- vp_z
    }
  }
  abax_mask <- if (has_abax_flag) {
    ra <- man_df$is_abaxial_pressed_leaf
    if (is.logical(ra)) !is.na(ra) & ra else if (is.numeric(ra)) !is.na(ra) & (ra != 0) else tolower(trimws(as.character(ra))) %in% c("true", "t", "1", "1.0", "yes")
  } else rep(FALSE, nrow(man_df))
  for (cl_n in unique(c(intersect(c(mm_cols, "petiole_to_blade_ratio", arch_med_cols, phot_cols, "abaxial_cie_l_sheet_delta", "blade_cie_l_sheet_delta", "abaxial_leaf_fraction"), names(man_df))))) man_df[[cl_n]] <- suppressWarnings(as.numeric(man_df[[cl_n]]))
  q75_fn <- function(v) { vf <- v[is.finite(v)]; if (length(vf) > 0L) round(stats::quantile(vf, probs = 0.75, na.rm = TRUE, names = FALSE), 4) else NA_real_ }
  med_fn <- function(v) { vf <- v[is.finite(v)]; k <- length(vf); if (k == 0L) NA_real_ else round(if (k == 1L) vf[1L] else if (k == 2L) 0.5 * (vf[1L] + vf[2L]) else if (k == 3L) vf[1L] + vf[2L] + vf[3L] - min(vf) - max(vf) else stats::median(vf), 4) }
  jk <- .resolve_ind_join_keys(agg_df, man_df); q75_cols <- intersect(c(mm_cols, "petiole_to_blade_ratio"), p_cols)
  arch_use <- intersect(arch_med_cols, p_cols); phot_use <- intersect(phot_cols, p_cols)
  agg_by_key <- function(k_vec, include_pid = FALSE) {
    sp_l <- split(seq_len(nrow(man_df)), k_vec); f_idx <- vapply(sp_l, `[`, integer(1), 1L)
    out <- data.frame(catalogNumber = as.character(man_df$catalogNumber[f_idx]), stringsAsFactors = FALSE)
    if (include_pid) out$plant_individual_id <- jk$spid[f_idx]
    for (cl in q75_cols) { vc <- man_df[[cl]]; out[[cl]] <- vapply(sp_l, function(ii) q75_fn(vc[ii]), numeric(1)) }
    for (cl in arch_use) { vc <- man_df[[cl]]; out[[cl]] <- vapply(sp_l, function(ii) med_fn(vc[ii]), numeric(1)) }
    for (cl in phot_use) { vc <- man_df[[cl]]; out[[cl]] <- vapply(sp_l, function(ii) { sa <- ii[!abax_mask[ii]]; med_fn(vc[if (length(sa) > 0L) sa else ii]) }, numeric(1)) }
    if ("abaxial_cie_l_sheet_delta" %in% p_cols) {
      va <- if ("abaxial_cie_l_sheet_delta" %in% names(man_df)) man_df$abaxial_cie_l_sheet_delta else NULL
      vb <- if ("blade_cie_l_sheet_delta" %in% names(man_df)) man_df$blade_cie_l_sheet_delta else NULL
      out$abaxial_cie_l_sheet_delta <- vapply(sp_l, function(ii) { u_ab <- if (has_abax_flag) ii[abax_mask[ii]] else ii; if (length(u_ab) == 0L) return(NA_real_); r1 <- if (!is.null(va)) med_fn(va[u_ab]) else NA_real_; if (is.finite(r1)) r1 else if (!is.null(vb) && has_abax_flag) med_fn(vb[u_ab]) else NA_real_ }, numeric(1))
    }
    if ("abaxial_leaf_fraction" %in% p_cols) { vf_ab <- if ("abaxial_leaf_fraction" %in% names(man_df)) man_df$abaxial_leaf_fraction else NULL; out$abaxial_leaf_fraction <- vapply(sp_l, function(ii) { r1 <- if (!is.null(vf_ab)) med_fn(vf_ab[ii]) else NA_real_; if (is.finite(r1)) r1 else if (has_abax_flag) round(mean(abax_mask[ii]), 4) else NA_real_ }, numeric(1)) }
    out
  }
  agg_cat <- agg_by_key(as.character(man_df$catalogNumber), include_pid = FALSE)
  agg_pid <- if (jk$has_pid) agg_by_key(paste0(as.character(man_df$catalogNumber), "__", jk$spid), include_pid = TRUE) else NULL
  idx_pid <- if (!is.null(agg_pid)) match(paste0(agg_df$catalogNumber, "__", jk$apid), paste0(agg_pid$catalogNumber, "__", agg_pid$plant_individual_id)) else rep(NA_integer_, nrow(agg_df))
  .backfill_cols_by_individual(agg_df, agg_pid, agg_cat, p_cols, jk$single_cat, idx_pid, match(as.character(agg_df$catalogNumber), agg_cat$catalogNumber), as_num = TRUE)
}

merge_reproductive_traits_by_individual <- function(agg_df, repro_path) {
  if (is.null(agg_df) || nrow(agg_df) == 0L || is.null(repro_path) || !nzchar(repro_path) || !file.exists(repro_path)) return(agg_df)
  repro_df <- tryCatch(utils::read.csv(repro_path, stringsAsFactors = FALSE), error = function(e) NULL)
  if (is.null(repro_df) || nrow(repro_df) == 0L || !("catalogNumber" %in% names(repro_df))) return(agg_df)
  if ("plant_height_mm" %in% names(repro_df) && !("plant_height_cm" %in% names(repro_df))) repro_df$plant_height_cm <- round(suppressWarnings(as.numeric(repro_df$plant_height_mm)) / 10.0, 2)
  if (any(c("is_calibrated_mm", "scale_source") %in% names(repro_df))) {
    cal_r <- is_step04_calibrated_mm(repro_df)
    for (rmc in intersect(c("involucre_height_mm", "involucre_width_mm", "plant_height_mm", "plant_height_cm"), names(repro_df))) { rv <- suppressWarnings(as.numeric(repro_df[[rmc]])); rv[!cal_r] <- NA_real_; repro_df[[rmc]] <- rv }
  }
  if (!("capitula_count" %in% names(repro_df)) && ("capitulum_count" %in% names(repro_df))) repro_df$capitula_count <- repro_df$capitulum_count
  if (any(c("capitula_count", "corymb_head_count_est") %in% names(repro_df))) {
    cc_v <- if ("capitula_count" %in% names(repro_df)) suppressWarnings(as.numeric(repro_df$capitula_count)) else rep(NA_real_, nrow(repro_df))
    ce_v <- if ("corymb_head_count_est" %in% names(repro_df)) suppressWarnings(as.numeric(repro_df$corymb_head_count_est)) else rep(NA_real_, nrow(repro_df))
    cc_v[!is.finite(cc_v)] <- NA_real_; ce_v[!is.finite(ce_v)] <- NA_real_; cc_eff <- ifelse(is.finite(cc_v) | is.finite(ce_v), pmax(cc_v, ce_v, na.rm = TRUE), NA_real_)
    l1_eff <- ifelse(is.finite(cc_eff) & cc_eff >= 1, round(log1p(cc_eff), 5), NA_real_)
    if (!("log1p_capitulum_count" %in% names(repro_df))) repro_df$log1p_capitulum_count <- l1_eff else { cur_l1 <- suppressWarnings(as.numeric(repro_df$log1p_capitulum_count)); cur_l1[is.finite(cc_eff)] <- l1_eff[is.finite(cc_eff)]; repro_df$log1p_capitulum_count <- cur_l1 }
  }
  cand_r <- c("AR_inv", "radiate_head_fraction", "capitula_count", "corymb_head_count_est", "anthesis_head_count", "fruiting_head_count", "Flower_MANY", "Seed_Fruit_MANY", "log1p_capitulum_count", "involucre_height_px", "involucre_width_px", "involucre_height_mm", "involucre_width_mm", "phyllary_tip_melanism_l", "phyllary_tip_melanism_a", "corymb_span_mm", "corymb_flatness_ratio", "corymb_peduncle_spacing_mm", "plant_height_mm", "plant_height_cm", "scape_to_basal_leaf_ratio", "is_bent_stem")
  r_val_cols <- intersect(names(repro_df), cand_r)
  r_val_cols <- r_val_cols[vapply(r_val_cols, function(cl) !(cl %in% names(agg_df)) || any(is.na(agg_df[[cl]])), logical(1))]
  if (length(r_val_cols) == 0L) return(agg_df)
  jk <- .resolve_ind_join_keys(agg_df, repro_df)
  r_sub_pid <- if (jk$has_pid) repro_df[!duplicated(paste0(as.character(repro_df$catalogNumber), "__", jk$spid)), , drop = FALSE] else NULL
  idx_pid <- if (!is.null(r_sub_pid)) {
    rp_s <- ifelse(is.na(r_sub_pid$plant_individual_id), 0L, suppressWarnings(as.integer(r_sub_pid$plant_individual_id))); rp_s[is.na(rp_s)] <- 0L
    match(paste0(agg_df$catalogNumber, "__", jk$apid), paste0(as.character(r_sub_pid$catalogNumber), "__", rp_s))
  } else rep(NA_integer_, nrow(agg_df))
  r_sub_cat <- repro_df[!duplicated(repro_df$catalogNumber), , drop = FALSE]
  .backfill_cols_by_individual(agg_df, r_sub_pid, r_sub_cat, r_val_cols, jk$single_cat, idx_pid, match(as.character(agg_df$catalogNumber), as.character(r_sub_cat$catalogNumber)), as_num = FALSE)
}

# Within-taxon size-residualized plasticity audit helpers live in step04_audit_zscore_ramet_utils.R
# so primary PC1..k, A1..Dk, and ECT_PC1..8 remain unadjusted for evolutionary stature differences.

audit_institutional_batch_effects <- function(morpho_df, output_csv = "outputs/reports/institutional_batch_effect_audit.csv", min_obs = 15, selected_features = NULL, pre_quarantine_audit = NULL) {
  if (!("institutionCode" %in% names(morpho_df))) return(NULL)
  dyn_sel <- if (!is.null(selected_features) && length(selected_features) > 0L) intersect(as.character(selected_features), names(morpho_df)) else discover_sorted_morph_cols(morpho_df, "^PC[0-9]+$")
  test_feats <- unique(c(intersect(c("PC1", "PC2"), names(morpho_df)), dyn_sel))
  test_feats <- test_feats[vapply(test_feats, function(fc) is.numeric(morpho_df[[fc]]) && sum(is.finite(morpho_df[[fc]])) >= 10L, logical(1))]
  valid_df <- morpho_df[!is.na(morpho_df$institutionCode) & nzchar(trimws(morpho_df$institutionCode)), , drop = FALSE]
  clean_b <- (!("authority_weight" %in% names(valid_df)) | (!is.na(valid_df$authority_weight) & valid_df$authority_weight > 0)) & (!("is_passive" %in% names(valid_df)) | is.na(valid_df$is_passive) | !as.logical(valid_df$is_passive)) & (!("morph_tier_source" %in% names(valid_df)) | is.na(valid_df$morph_tier_source) | !(valid_df$morph_tier_source %in% c("Cauline_Only_Fallback", "Transitional_Passive")))
  if (sum(clean_b, na.rm = TRUE) >= 10L && length(unique(valid_df$institutionCode[clean_b])) >= 2L) valid_df <- valid_df[clean_b, , drop = FALSE]
  if (nrow(valid_df) < 10L || length(test_feats) == 0L) return(NULL)
  inst_counts <- table(valid_df$institutionCode); rep_insts <- names(inst_counts[inst_counts >= min_obs])
  audit_subset <- if (length(rep_insts) >= 2L) valid_df[valid_df$institutionCode %in% rep_insts, , drop = FALSE] else valid_df
  audit_subset$institutionCode <- droplevels(factor(audit_subset$institutionCode))
  if (!("species_standardized" %in% names(audit_subset))) audit_subset$species_standardized <- if ("scientificName" %in% names(audit_subset)) audit_subset$scientificName else "Unassigned_Packera"
  audit_subset$species_standardized <- droplevels(factor(audit_subset$species_standardized)); if (nlevels(audit_subset$institutionCode) < 2L) return(NULL)
  fits <- list(); rows_out <- list(); raw_ps <- numeric(0); pre_eb_map <- attr(morpho_df, "pre_eb_batch_partial_eta_sq")
  aux_ba_cols <- intersect(c("institutionCode", "species_standardized", "authority_weight", "spatial_balance_weight", "regional_group"), names(audit_subset))
  eval_feat_ba <- function(feat) {
    sub_f <- audit_subset[is.finite(audit_subset[[feat]]), unique(c(feat, aux_ba_cols)), drop = FALSE]
    sub_f$institutionCode <- droplevels(sub_f$institutionCode); sub_f$species_standardized <- droplevels(sub_f$species_standardized)
    if (nrow(sub_f) < 6L || nlevels(sub_f$institutionCode) < 2L || stats::var(sub_f[[feat]], na.rm = TRUE) <= 1e-12) return(NULL)
    w_bf <- (if ("authority_weight" %in% names(sub_f)) suppressWarnings(as.numeric(sub_f$authority_weight)) else rep(1.0, nrow(sub_f))) * (if ("spatial_balance_weight" %in% names(sub_f)) suppressWarnings(as.numeric(sub_f$spatial_balance_weight)) else rep(1.0, nrow(sub_f)))
    w_bf[!is.finite(w_bf) | w_bf <= 0] <- 1.0
    rg_raw <- if ("regional_group" %in% names(sub_f)) trimws(as.character(sub_f$regional_group)) else rep("", nrow(sub_f))
    rg_ok <- !is.na(rg_raw) & nzchar(rg_raw) & !(rg_raw %in% c("Unassigned", "Unknown", "NA")); rg_clean <- unique(rg_raw[rg_ok])
    sub_f$.rg_clean <- factor(ifelse(rg_ok, rg_raw, "Unassigned")); has_sp <- nlevels(sub_f$species_standardized) >= 2L; cand_pairs <- list()
    if (length(rg_clean) >= 2L) { rhs_r <- if (has_sp) "species_standardized + .rg_clean" else ".rg_clean"; cand_pairs[[1L]] <- list(red = stats::as.formula(paste(feat, "~", rhs_r)), full = stats::as.formula(paste(feat, "~", rhs_r, "+ institutionCode")), min_df = 3L) }
    if (has_sp) cand_pairs[[length(cand_pairs) + 1L]] <- list(red = stats::as.formula(paste(feat, "~ species_standardized")), full = stats::as.formula(paste(feat, "~ species_standardized + institutionCode")), min_df = 2L)
    cand_pairs[[length(cand_pairs) + 1L]] <- list(red = stats::as.formula(paste(feat, "~ 1")), full = stats::as.formula(paste(feat, "~ institutionCode")), min_df = 1L)
    sel_pair <- NULL; for (cp in cand_pairs) { rk_f <- qr(stats::model.matrix(cp$full, data = sub_f))$rank; if (rk_f > qr(stats::model.matrix(cp$red, data = sub_f))$rank && (nrow(sub_f) - rk_f) >= cp$min_df) { sel_pair <- cp; break } }
    if (is.null(sel_pair)) return(NULL)
    fit_red <- stats::lm(sel_pair$red, data = sub_f, weights = w_bf); fit_full <- stats::lm(sel_pair$full, data = sub_f, weights = w_bf); aov_cmp <- stats::anova(fit_red, fit_full); s_f <- summary(fit_full)
    df_i <- as.integer(aov_cmp$Df[2L]); df_r <- as.integer(aov_cmp$Res.Df[2L]); ss_i <- max(0.0, as.numeric(aov_cmp[["Sum of Sq"]][2L])); ss_r <- max(0.0, as.numeric(aov_cmp$RSS[2L]))
    if (is.na(df_i) || df_i <= 0L || is.na(df_r) || df_r <= 0L) return(NULL)
    f_val <- as.numeric(aov_cmp$F[2L]); pv_f <- as.numeric(aov_cmp[["Pr(>F)"]][2L]); if (!is.finite(f_val)) f_val <- 0.0; if (!is.finite(pv_f)) pv_f <- 1.0
    r2_f <- ss_i / max(ss_i + ss_r, 1e-12); raw_ft <- sub("_std$", "", feat)
    pre_eta_f <- if (!is.null(pre_eb_map) && feat %in% names(pre_eb_map) && is.finite(pre_eb_map[[feat]])) as.numeric(pre_eb_map[[feat]]) else if (!is.null(pre_eb_map) && raw_ft %in% names(pre_eb_map) && is.finite(pre_eb_map[[raw_ft]])) as.numeric(pre_eb_map[[raw_ft]]) else r2_f
    row_df <- data.frame(Response = c(feat, feat), Term = c("institutionCode", "Residuals"), Df = c(df_i, df_r), Sum_Sq = round(c(ss_i, ss_r), 4), Mean_Sq = round(c(ss_i / df_i, ss_r / df_r), 4), F_value = c(round(f_val, 4), NA), p_value = c(signif(pv_f, 4), NA), P_value = c(signif(pv_f, 4), NA), p_value_bh = c(NA_real_, NA_real_), R_squared = round(c(r2_f, NA), 4), Adj_R_squared = round(c(s_f$adj.r.squared, NA), 4), partial_eta_sq = round(c(r2_f, NA), 4), pre_eb_partial_eta_sq = round(c(pre_eta_f, NA), 4), Batch_Effect_Status = c(ifelse(r2_f < 0.05, "Pass (<0.05)", "Exceeds 0.05"), NA), stringsAsFactors = FALSE)
    list(feat = feat, fit = fit_full, pv = pv_f, row = row_df)
  }
  n_w_ba <- if (length(test_feats) >= 6L && nrow(audit_subset) >= 400L && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(64L, length(test_feats)) else 1L
  ba_res <- if (n_w_ba > 1L && exists("plantmatics_par_lapply", mode = "function")) plantmatics_par_lapply(test_feats, eval_feat_ba, mc.cores = n_w_ba, mc.preschedule = FALSE) else lapply(test_feats, eval_feat_ba)
  for (el in ba_res) if (!is.null(el)) { fits[[el$feat]] <- el$fit; raw_ps <- c(raw_ps, el$pv); rows_out[[length(rows_out) + 1L]] <- el$row }
  if (length(rows_out) == 0L) return(NULL)
  anova_df <- do.call(rbind, rows_out); inst_rows <- which(anova_df$Term == "institutionCode"); q_bh <- stats::p.adjust(raw_ps, method = "BH"); anova_df$p_value_bh[inst_rows] <- signif(q_bh, 4)
  anova_df$Batch_Effect_Status[inst_rows] <- ifelse(anova_df$partial_eta_sq[inst_rows] >= 0.05 & q_bh < 0.05, "Exceeds 0.05 (q_BH < 0.05)", ifelse(anova_df$partial_eta_sq[inst_rows] < 0.05, "Pass (<0.05)", "Pass (q_BH >= 0.05)"))
  if (is.data.frame(pre_quarantine_audit) && nrow(pre_quarantine_audit) > 0L && all(c("feature", "partial_eta_sq", "p_value_bh", "quarantined") %in% names(pre_quarantine_audit))) {
    pq_q <- pre_quarantine_audit[(as.logical(pre_quarantine_audit$quarantined) %in% TRUE) & !(pre_quarantine_audit$feature %in% unique(anova_df$Response)), , drop = FALSE]
    if (nrow(pq_q) > 0L) anova_df <- rbind(anova_df, data.frame(Response = pq_q$feature, Term = "institutionCode", Df = NA_integer_, Sum_Sq = NA_real_, Mean_Sq = NA_real_, F_value = NA_real_, p_value = pq_q$p_value_bh, P_value = pq_q$p_value_bh, p_value_bh = pq_q$p_value_bh, R_squared = round(pq_q$partial_eta_sq, 4), Adj_R_squared = NA_real_, partial_eta_sq = round(pq_q$partial_eta_sq, 4), pre_eb_partial_eta_sq = round(pq_q$partial_eta_sq, 4), Batch_Effect_Status = "Quarantined (Pre-Modeling Gate)", stringsAsFactors = FALSE))
  }
  if (!is.null(output_csv) && nzchar(output_csv)) { dir.create(dirname(output_csv), recursive = TRUE, showWarnings = FALSE); tmp_ba <- paste0(output_csv, ".", Sys.getpid(), ".tmp"); write.csv(anova_df, file = tmp_ba, row.names = FALSE); file.rename(tmp_ba, output_csv) }
  invisible(list(lm_pc1 = fits[["PC1"]], lm_pc2 = fits[["PC2"]], models = fits, anova_table = anova_df))
}

.compute_within_allom_deme_rrpp_r <- function(Y, gold_df, eff_weight, fit_within, permutations = 999L, seed = 42L) {
  n_g <- nrow(gold_df); w_pos <- pmax(1e-6, as.numeric(eff_weight)); sw <- sqrt(w_pos)
  has_sp <- ("scientificName" %in% names(gold_df)) && (nlevels(droplevels(factor(gold_df$scientificName))) >= 2L)
  fit_tx <- if (has_sp) stats::lm(Y ~ scientificName, data = gold_df, weights = w_pos) else stats::lm(Y ~ 1, data = gold_df, weights = w_pos)
  E0 <- as.matrix(stats::residuals(fit_tx)); Ew0 <- E0 * sw; ss_r <- sum(Ew0^2)
  x_lm <- if (has_sp) stats::lm(log_centsize ~ scientificName, data = gold_df, weights = w_pos) else stats::lm(log_centsize ~ 1, data = gold_df, weights = w_pos)
  u_v <- as.numeric(stats::residuals(x_lm)) * sw; u_n2 <- sum(u_v^2)
  if (!is.finite(ss_r) || ss_r <= 1e-12 || !is.finite(u_n2) || u_n2 <= 1e-12 || (n_g - fit_within$rank) < 1L) return(list(r2_within = 0.0, p_within = 1.0))
  u_hat <- u_v / sqrt(u_n2); r2_obs <- min(1.0, max(0.0, sum(as.numeric(crossprod(u_hat, Ew0))^2) / ss_r))
  deme_b <- if (exists("build_taxon_blind_gathering_deme_folds", mode = "function")) tryCatch(build_taxon_blind_gathering_deme_folds(gold_df, n_obs = n_g, deme_radius_km = 10.0), error = function(e) seq_len(n_g)) else seq_len(n_g)
  sp_blks <- lapply(split(seq_len(n_g), if (has_sp) as.character(gold_df$scientificName) else rep("ALL", n_g)), function(ig) list(idx = ig, blks = unname(split(ig, deme_b[ig]))))
  had_s <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE); old_s <- if (had_s) get(".Random.seed", envir = .GlobalEnv, inherits = FALSE) else NULL
  on.exit({ if (had_s) assign(".Random.seed", old_s, envir = .GlobalEnv) else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv) }, add = TRUE)
  set.seed(as.integer(if (!is.null(seed) && is.finite(seed)) seed else 42L)); B_n <- max(19L, min(999L, as.integer(permutations)))
  Q0 <- qr.Q(qr(sw * (if (has_sp) stats::model.matrix(~ scientificName, data = gold_df) else matrix(1.0, n_g, 1L)))); ge_cnt <- 0L
  for (b in seq_len(B_n)) {
    p_idx <- integer(n_g)
    for (sb in sp_blks) p_idx[sb$idx] <- if (length(sb$blks) >= 2L) unlist(sb$blks[sample.int(length(sb$blks))], use.names = FALSE) else sb$idx[sample.int(length(sb$idx))]
    Ep <- E0[p_idx, , drop = FALSE] * sw; Ep_r <- Ep - Q0 %*% crossprod(Q0, Ep); sr_b <- sum(Ep_r^2)
    r2_b <- if (is.finite(sr_b) && sr_b > 1e-12) sum(as.numeric(crossprod(u_hat, Ep_r))^2) / sr_b else 0.0
    if (is.finite(r2_b) && r2_b >= (r2_obs - 1e-12)) ge_cnt <- ge_cnt + 1L
  }
  list(r2_within = r2_obs, p_within = (1.0 + ge_cnt) / (B_n + 1.0))
}

.resolve_step04_allometry_cohort <- function(morpho_df, sym_names) {
  n <- if (is.null(morpho_df) || !is.data.frame(morpho_df)) 0L else nrow(morpho_df)
  if (n == 0L) return(list(valid_idx = integer(0), scale_tier = "uncalibrated_insufficient", log_centsize_vec = numeric(0), plot_df = data.frame(catalogNumber = "INSUFFICIENT", species_standardized = "Packera", scientificName = "Packera", log_centsize = 0.0, PC1 = 0.0, solidity = 0.85, stringsAsFactors = FALSE)))
  sym_ok <- if (length(sym_names) >= 4L && all(sym_names %in% names(morpho_df))) stats::complete.cases(morpho_df[, sym_names, drop = FALSE]) else rep(FALSE, n)
  cal_prim <- is_step04_calibrated_mm(morpho_df)
  lc_mm <- if ("log_centsize_mm" %in% names(morpho_df)) suppressWarnings(as.numeric(morpho_df$log_centsize_mm)) else rep(NA_real_, n)
  lc_raw <- if ("log_centsize" %in% names(morpho_df)) suppressWarnings(as.numeric(morpho_df$log_centsize)) else rep(NA_real_, n)
  lc_prim <- ifelse(is.finite(lc_mm), lc_mm, lc_raw)
  valid_idx <- which(cal_prim & is.finite(lc_prim) & sym_ok)
  if (length(valid_idx) >= 10L) return(list(valid_idx = valid_idx, scale_tier = "verified_ruler", log_centsize_vec = lc_prim, plot_df = NULL))
  ss <- if ("scale_source" %in% names(morpho_df)) tolower(trimws(as.character(morpho_df$scale_source))) else rep("", n); ss[is.na(ss)] <- ""
  ppm <- if ("pixels_per_mm" %in% names(morpho_df)) suppressWarnings(as.numeric(morpho_df$pixels_per_mm)) else rep(NA_real_, n)
  num_c <- function(nm) if (nm %in% names(morpho_df)) suppressWarnings(as.numeric(morpho_df[[nm]])) else rep(NA_real_, n)
  lcu <- num_c("log_centsize_unboxed"); cs_px <- num_c("centroid_size_px"); a_px <- num_c("area_px")
  lc_cs <- ifelse(is.finite(cs_px) & cs_px > 0 & is.finite(ppm) & ppm > 0, log10(cs_px / ppm), NA_real_)
  lc_ap <- ifelse(is.finite(a_px) & a_px > 0 & is.finite(ppm) & ppm > 0, log10(sqrt(a_px) / ppm), NA_real_)
  lc_fb <- ifelse(is.finite(lcu), lcu, ifelse(is.finite(lc_cs), lc_cs, lc_ap))
  fb_idx <- which((ss == "tick_lattice_unboxed") & is.finite(ppm) & ppm >= 4.0 & ppm <= 45.0 & is.finite(lc_fb) & sym_ok)
  if (length(fb_idx) >= 10L) { message("[Allometry Fallback] N_verified_ruler < 10; running diagnostic RRPP allometry on tick_lattice_unboxed scale tier."); return(list(valid_idx = fb_idx, scale_tier = "tick_lattice_unboxed", log_centsize_vec = lc_fb, plot_df = NULL)) }
  plot_df <- morpho_df; lc_disp <- ifelse(cal_prim & is.finite(lc_prim), lc_prim, ifelse(is.finite(lc_fb), lc_fb, ifelse(is.finite(a_px) & a_px > 0, log10(sqrt(pmax(a_px, 1.0))), 0.0)))
  lc_disp[!is.finite(lc_disp)] <- if (any(is.finite(lc_disp))) stats::median(lc_disp[is.finite(lc_disp)]) else 0.0; plot_df$log_centsize <- lc_disp
  if (!((("PC1_raw" %in% names(plot_df)) && any(is.finite(suppressWarnings(as.numeric(plot_df$PC1_raw))))) || (("PC1" %in% names(plot_df)) && any(is.finite(suppressWarnings(as.numeric(plot_df$PC1))))))) { sol_v <- num_c("solidity"); plot_df$PC1 <- ifelse(is.finite(sol_v), sol_v, 0.0) }
  list(valid_idx = integer(0), scale_tier = "uncalibrated_insufficient", log_centsize_vec = lc_prim, plot_df = plot_df)
}

.emit_insufficient_allometry_audit <- function(plot_df, output_report, output_plot, write_csv_fn, plot_fn) {
  anova_df <- data.frame(Term = "Insufficient_Calibrated_Specimens", Df = 0L, SumOfSqs = NA_real_, R2 = NA_real_, F = NA_real_, p_value = NA_real_, Slopes_Homogeneous = NA, Scale_Tier = "uncalibrated_insufficient", stringsAsFactors = FALSE)
  if (!is.null(output_report) && nzchar(output_report)) write_csv_fn(anova_df, output_report)
  if (!is.null(output_plot) && nzchar(output_plot) && is.function(plot_fn)) plot_fn(plot_df, 0.0, 1.0, 0.0, output_plot, p_int = 1.0)
  anova_df
}

.finalize_gmm_bic_table <- function(bic_table, raw_k, best_k, best_name, n_core_g, n_eff_ratio, p_g, bic_raw_mat, did_merge, did_icl_collapse) {
  n_core_g <- max(2.0, n_core_g); n_eff_g <- max(2.0, n_core_g * min(1.0, max(0.10, n_eff_ratio)))
  k_par_vec <- .compute_exact_mclust_params(bic_table$K, p_g, bic_mat = bic_raw_mat, default_model = best_name, explicit_n_params = if ("n_params" %in% names(bic_table)) bic_table$n_params else NULL)
  r_eff <- n_eff_g / n_core_g
  bic_neff <- r_eff * (bic_table$BIC + k_par_vec * log(n_core_g)) - k_par_vec * log(n_eff_g)
  bic_table$Delta_BIC_prev <- c(0, diff(bic_table$BIC))
  bic_table$Two_Delta_BIC <- round(bic_table$BIC - bic_table$BIC[1], 2); bic_table$BayesFactor_vs_Null <- round(bic_neff - bic_neff[1], 2)
  did_seq_step <- grepl("_SeqBootStepped", best_name, fixed = TRUE)
  bic_table$Evidence <- vapply(seq_len(nrow(bic_table)), function(idx_b) {
    if (idx_b == 1L) return("Null Model (G = 1)"); val <- bic_table$Two_Delta_BIC[idx_b]
    ev_str <- if (is.na(val) || val < 0) "Negative (favors G = 1)" else if (val < 2) "Weak / Inconclusive" else if (val < 6) "Positive Evidence" else if (val < 10) "Strong Evidence" else "Decisive Evidence (Species Boundary)"
    if (isTRUE(did_merge) && bic_table$K[idx_b] > best_k) ev_str <- paste0(ev_str, sprintf(" [Ridgeline Merged -> K=%d]", best_k))
    if (isTRUE(did_icl_collapse) && bic_table$K[idx_b] > best_k) ev_str <- paste0(ev_str, " [ICL/Bootstrap Collapsed -> K=1]")
    if (isTRUE(did_seq_step) && !isTRUE(did_icl_collapse) && bic_table$K[idx_b] > best_k) ev_str <- paste0(ev_str, sprintf(" [SeqBoot Stepped -> K=%d]", best_k))
    ev_str
  }, character(1L))
  bic_table$optimal_K_raw <- as.integer(raw_k); bic_table$optimal_K_merged <- as.integer(best_k); bic_table$selected_model <- as.character(best_name)[1L]; bic_table
}
