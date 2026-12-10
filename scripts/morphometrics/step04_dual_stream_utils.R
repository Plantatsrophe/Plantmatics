# ==============================================================================
# Module: scripts/morphometrics/step04_dual_stream_utils.R
# Project: Plantmatics | Affiliation: UNC-Chapel Hill Herbarium (NCU)
#
# Description:
#   Step 04 Morphometric Dual-Stream engine:
#     1. Exploratory Stream B Direct Variable Selection
#        (`select_step04_stream_b_gmm_matrix_r`): In intraspecific mode,
#        bypasses tandem 6-PC MFA (Chang 1983) and executes Raftery & Dean
#        (2006) / Scrucca & Raftery (2018) `run_bounded_clustvarsel()` directly
#        on the batch-screened, point-mass-free organ trait pool.
#     2. Spatial-Autocorrelation-Preserving MSR Gaussian Field Bootstrap LRT
#        (`run_spatial_msr_gmm_bootstrap_lrt_r`): Tests K=1 vs K=2 against a
#        unimodal Gaussian random field preserving the empirical 15-km deme
#        Moran spatial power spectrum (Wagner & Dray 2015) and K=1 covariance.
#     3. Confirmatory Stream A External Hypothesis Audit
#        (`run_step04_stream_a_confirmatory_cda_r`): 5-fold 15-km deme-blocked
#        OOF shrinkage CDA + deme-blocked permutation test on external
#        voucher-intrinsic hypotheses (Biological Allopatry, C1/C2 cytotypes,
#        heterotypic basionyms) exported to `morph_stream_a_hypotheses.csv`.
# ==============================================================================

if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)

.s04_ds_source <- function(rel_path, fn_name) {
  if (exists(fn_name, mode = "function")) return(invisible(TRUE))
  if (exists("packera_source_once", mode = "function")) return(packera_source_once(rel_path, fn_name, optional = TRUE))
  if (file.exists(rel_path)) { source(rel_path); return(invisible(TRUE)) }
  invisible(FALSE)
}

.s04_ds_source("scripts/analysis/step06_msr_mlpe_utils.R", "build_msr_spatial_basis_r")
.s04_ds_source("scripts/analysis/step05_mst_disjunction_utils.R", "compute_geographic_disjunction_audit")

.s04_ds_save_seed <- function() {
  hs <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  list(had = hs, old = if (hs) get(".Random.seed", envir = .GlobalEnv, inherits = FALSE) else NULL)
}

.s04_ds_restore_seed <- function(st) {
  if (isTRUE(st$had)) assign(".Random.seed", st$old, envir = .GlobalEnv)
  else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
}

.s04_ds_valid_geo_mask <- function(df) {
  n <- if (is.data.frame(df)) nrow(df) else 0L
  if (n == 0L || !all(c("decimalLatitude", "decimalLongitude") %in% names(df))) return(rep(FALSE, n))
  lat <- suppressWarnings(as.numeric(df$decimalLatitude))
  lon <- suppressWarnings(as.numeric(df$decimalLongitude))
  ok <- is.finite(lat) & is.finite(lon) & lat >= -90.0 & lat <= 90.0 & lon >= -180.0 & lon <= 180.0 &
    !(abs(lat) < 1e-4 & abs(lon) < 1e-4)
  if ("is_centroid_or_inst_coord" %in% names(df)) {
    qc <- tolower(trimws(as.character(df$is_centroid_or_inst_coord))) %in% c("1", "1.0", "true", "t", "yes")
    ok <- ok & !qc
  }
  ok
}

.s04_score_1d_bimodality_dbic <- function(x_vec, seed = 42L) {
  x <- as.numeric(x_vec[is.finite(x_vec)])
  n <- length(x)
  if (n < 16L || !isTRUE(stats::sd(x) > 1e-6)) return(-Inf)
  min_comp <- max(4L, as.integer(floor(0.05 * n)))
  if (requireNamespace("mclust", quietly = TRUE)) {
    st_s <- .s04_ds_save_seed(); on.exit(.s04_ds_restore_seed(st_s), add = TRUE)
    set.seed(as.integer(seed))
    mu1 <- mean(x); v1 <- max(1e-12, mean((x - mu1)^2))
    bic1 <- 2.0 * sum(stats::dnorm(x, mean = mu1, sd = sqrt(v1), log = TRUE)) - 2.0 * log(n)
    m2 <- tryCatch(mclust::Mclust(x, G = 2L, modelNames = c("E", "V"), verbose = FALSE), error = function(e) NULL)
    if (!is.null(m2) && is.finite(m2$bic) && !is.null(m2$classification)) {
      tb <- table(m2$classification)
      if (length(tb) == 2L && min(as.integer(tb)) >= min_comp) return(as.numeric(m2$bic - bic1))
    }
  }
  xc <- (x - mean(x)) / stats::sd(x)
  sk <- mean(xc^3); ku <- max(1.0, mean(xc^4))
  (sk^2 + 1.0) / ku
}

.s04_select_bimodal_organ_pool <- function(X_cand, core_idx, max_cols = 16L, seed = 42L) {
  cns <- colnames(X_cand)
  if (length(cns) <= max_cols) return(cns)
  # Serial pure-memory 1D mixture scan (~25 columns finishes in < 150 ms)
  scores <- stats::setNames(vapply(seq_along(cns), function(j) {
    .s04_score_1d_bimodality_dbic(X_cand[core_idx, cns[j]], seed = as.integer(seed) + j)
  }, numeric(1L)), cns)
  base_nm <- sub("_std$", "", cns)
  organ_blocks <- list(
    Vestiture = c("vest_white_wool_frac", "vest_wool_whiteness_idx", "blade_cie_l_q85_sheet_delta", "abaxial_cie_l_sheet_delta", "basal_to_cauline_wool_delta", "vest_gabor_fine"),
    Habit = c("stolon_bridge_score", "root_spread_ar", "plant_height_cm", "petiole_length_mm"),
    Capitulum = c("log1p_capitulum_count", "corymb_flatness_ratio", "involucre_height_mm", "phyllary_tip_melanism_l", "corymb_span_mm", "corymb_peduncle_spacing_mm"),
    Cauline = c("auriculate_clasping_score", "heteroblasty_ect_distance", "ontogeny_solidity_slope", "ontogeny_ar_slope", "ontogeny_efa_slope_pc1", "ontogeny_ect_slope_pc1"),
    Foliar = c("base_angle_deg", "basal_cordate_index", "aspect_ratio", "solidity", "margin_serration_index", "sinus_indentation_ratio", "lateral_lobe_count", "dissection_index", "petiole_to_blade_ratio")
  )
  prio <- unique(c(intersect(paste0("PC", 1:3), cns), intersect(paste0("ECT_PC", 1:2, "_std"), cns)))
  for (blk in organ_blocks) {
    hit <- cns[base_nm %in% blk]
    if (length(hit) > 0L) prio <- unique(c(prio, hit[order(scores[hit], decreasing = TRUE)][1L]))
  }
  rem_c <- setdiff(cns, prio)
  unique(c(prio, rem_c[order(scores[rem_c], decreasing = TRUE)]))[seq_len(min(max_cols, length(cns)))]
}

select_step04_stream_b_gmm_matrix_r <- function(
  X_full, sub_v, df_raw, ref_cand, pc_guard_cols, has_pc_g, valid_rows,
  mfa_blocks, is_intra_gmm, use_clustvarsel, max_k, seed_i
) {
  X_g_sel <- X_full[ref_cand, , drop = FALSE]
  if (!is.null(attr(df_raw, "raw_pc_variances"))) attr(X_g_sel, "raw_pc_variances") <- attr(df_raw, "raw_pc_variances")
  selected_cols <- select_morphometric_subspace(X_g_sel, aux_df = sub_v[ref_cand, , drop = FALSE])
  if (any(!has_pc_g[valid_rows])) {
    ect_in_x <- grep("^ECT_PC[0-9]+(_std)?$", colnames(X_full), value = TRUE)
    if (length(ect_in_x) > 0L) selected_cols <- unique(c(selected_cols, ect_in_x[seq_len(min(3L, length(ect_in_x)))]))
  }
  X_sub <- X_full[, selected_cols, drop = FALSE]
  X_mah <- X_sub[, if (length(intersect(pc_guard_cols, colnames(X_sub))) > 0L) intersect(pc_guard_cols, colnames(X_sub)) else colnames(X_sub), drop = FALSE]
  mahal_outliers <- screen_regime_stratified_mcd_outliers(
    X_mah, fit_pos = which(ref_cand), solidity_vec = sub_v$solidity, is_dissected_vec = sub_v$is_dissected,
    k_mcd = ncol(X_mah), p_cutoff = 0.005, seed = seed_i,
    immune_mask = .identify_type_specimen_vec(sub_v)$is_type_specimen
  )
  core_idx <- if (sum(ref_cand & !mahal_outliers, na.rm = TRUE) >= 6L) which(ref_cand & !mahal_outliers) else which(ref_cand)
  core_mask <- rep(FALSE, nrow(X_full)); core_mask[core_idx] <- TRUE

  if (isTRUE(is_intra_gmm)) {
    # Stream B intraspecific bypass: avoid tandem 6-PC MFA (Chang 1983); run direct BIC variable selection on screened pool
    X_cand <- as.matrix(X_full); storage.mode(X_cand) <- "double"
    sds_c <- apply(X_cand[core_idx, , drop = FALSE], 2L, stats::sd, na.rm = TRUE)
    mus_c <- colMeans(X_cand[core_idx, , drop = FALSE], na.rm = TRUE)
    keep_v <- is.finite(sds_c) & (sds_c > 1e-6)
    if (sum(keep_v) >= 2L) {
      X_cand <- sweep(sweep(X_cand[, keep_v, drop = FALSE], 2L, mus_c[keep_v], "-"), 2L, sds_c[keep_v], "/")
      if (ncol(X_cand) > 16L) {
        keep_16 <- .s04_select_bimodal_organ_pool(X_cand, core_idx, max_cols = 16L, seed = seed_i)
        X_cand <- X_cand[, keep_16, drop = FALSE]
      }
      skip_cvs <- identical(trimws(Sys.getenv("PLANTMATICS_SKIP_CLUSTVARSEL", unset = "")), "1")
      cvs <- if (!skip_cvs && length(core_idx) >= 20L && ncol(X_cand) >= 3L && exists("run_bounded_clustvarsel", mode = "function")) {
        run_bounded_clustvarsel(X_cand, core_idx, max_k = min(as.integer(max_k), 5L), seed = seed_i)
      } else NULL
      if (!is.null(cvs) && length(cvs$subset) >= 2L) {
        sb_cols <- colnames(X_cand)[cvs$subset]
        return(list(X = X_cand[, sb_cols, drop = FALSE], selected_cols = sb_cols, core_idx = core_idx,
                    core_mask = core_mask, stream_b_selected_vars = paste(sb_cols, collapse = ";"), bypassed_mfa = TRUE))
      }
      fb_cols <- intersect(selected_cols, colnames(X_cand))
      if (length(fb_cols) < 2L) fb_cols <- colnames(X_cand)[seq_len(min(ncol(X_cand), 6L))]
      return(list(X = X_cand[, fb_cols, drop = FALSE], selected_cols = fb_cols, core_idx = core_idx,
                  core_mask = core_mask, stream_b_selected_vars = paste(fb_cols, collapse = ";"), bypassed_mfa = TRUE))
    }
  }

  # Interspecific path preserves Escofier-Pages MFA + optional clustvarsel
  X_out <- X_sub
  mfa_p <- if (!is.null(mfa_blocks) && length(mfa_blocks) >= 2L && exists("project_multiblock_mfa_gmm_space", mode = "function")) {
    project_multiblock_mfa_gmm_space(sub_v, mfa_blocks, ref_mask = core_mask, n_pcs = 6L)
  } else NULL
  if (!is.null(mfa_p)) { X_out <- mfa_p$X_mfa; selected_cols <- unique(c(selected_cols, mfa_p$used_cols)) }
  if (requireNamespace("clustvarsel", quietly = TRUE) && isTRUE(use_clustvarsel)) {
    cvs <- if (exists("run_bounded_clustvarsel", mode = "function")) run_bounded_clustvarsel(X_out, core_idx, max_k = max_k, seed = seed_i) else NULL
    if (!is.null(cvs) && length(cvs$subset) >= 2L) { selected_cols <- colnames(X_out)[cvs$subset]; X_out <- X_out[, cvs$subset, drop = FALSE] }
  }
  list(X = X_out, selected_cols = selected_cols, core_idx = core_idx, core_mask = core_mask,
       stream_b_selected_vars = NA_character_, bypassed_mfa = FALSE)
}

.s04_ds_safe_chol <- function(S_mat) {
  p <- ncol(S_mat)
  S_sym <- 0.5 * (S_mat + t(S_mat))
  S_sym[!is.finite(S_sym)] <- 0.0
  diag_m <- max(1e-6, mean(pmax(diag(S_sym), 1e-6)))
  for (jit in c(1e-8, 1e-6, 1e-4, 1e-2)) {
    ch <- tryCatch(chol(S_sym + diag(jit * diag_m, p)), error = function(e) NULL)
    if (!is.null(ch)) return(ch)
  }
  diag(sqrt(pmax(diag(S_sym), 1e-4)), p)
}

run_spatial_msr_gmm_bootstrap_lrt_r <- function(
  X_core, sub_v_core, g_null = 1L, g_alt = 2L, modelNames = NULL,
  B = 199L, seed = 42L, alpha = 0.05, deme_km = 15.0
) {
  if (as.integer(g_null) != 1L || !is.data.frame(sub_v_core) || nrow(sub_v_core) != nrow(X_core)) return(NULL)
  if (!exists("build_msr_spatial_basis_r", mode = "function") || !exists(".fit_g_pair", mode = "function")) return(NULL)
  n_c <- nrow(X_core); p_c <- ncol(X_core)
  if (n_c < 15L || p_c < 1L) return(NULL)
  geo_ok <- .s04_ds_valid_geo_mask(sub_v_core)
  if (sum(geo_ok) < 15L) return(NULL)
  if (!all(geo_ok)) {
    X_core <- X_core[geo_ok, , drop = FALSE]
    sub_v_core <- sub_v_core[geo_ok, , drop = FALSE]
    n_c <- nrow(X_core)
    geo_ok <- rep(TRUE, n_c)
  }

  lat <- suppressWarnings(as.numeric(sub_v_core$decimalLatitude))
  lon <- suppressWarnings(as.numeric(sub_v_core$decimalLongitude))
  deg_lat <- max(0.05, as.numeric(deme_km) / 111.32)
  deg_lon <- max(0.05, as.numeric(deme_km) / (111.32 * max(0.30, cos(stats::median(lat[geo_ok]) * pi / 180.0))))
  deme_key <- ifelse(geo_ok, paste0(floor(lat / deg_lat), "_", floor(lon / deg_lon)), NA_character_)
  u_demes <- sort(unique(stats::na.omit(deme_key)))
  m_d <- length(u_demes)
  if (m_d < 10L) return(NULL)

  d_lat <- vapply(u_demes, function(dk) mean(lat[deme_key == dk], na.rm = TRUE), numeric(1L))
  d_lon <- vapply(u_demes, function(dk) mean(lon[deme_key == dk], na.rm = TRUE), numeric(1L))
  d_geo <- if (exists("packera_haversine_km", mode = "function")) {
    packera_haversine_km(d_lat, d_lon, pairwise = TRUE, earth_radius_km = 6371.0088)
  } else as.matrix(stats::dist(cbind(d_lon, d_lat))) * 111.0
  diag(d_geo) <- 0.0
  if (!any(is.finite(d_geo)) || max(d_geo, na.rm = TRUE) <= 1.0) return(NULL)
  msr_b <- build_msr_spatial_basis_r(d_geo)
  if (is.null(msr_b) || !is.matrix(msr_b$V) || ncol(msr_b$V) < 3L) return(NULL)

  st_s <- .s04_ds_save_seed(); on.exit(.s04_ds_restore_seed(st_s), add = TRUE)
  seed_base <- as.integer(if (!is.null(seed) && is.finite(seed)) seed else 42L)
  B_eff <- max(19L, as.integer(B))
  has_mclust <- if (exists(".ensure_mclust_attached", mode = "function")) .ensure_mclust_attached() else requireNamespace("mclust", quietly = TRUE)
  mn_use <- if (p_c == 1L) NULL else modelNames
  obs_pair <- .fit_g_pair(X_core, 1L, as.integer(g_alt), mn_use, mn_use, has_mclust, seed_base)
  if (!isTRUE(obs_pair$ok)) return(NULL)
  fit_null <- obs_pair$fit_null; fit_alt <- obs_pair$fit_alt
  obs_lrt <- max(0.0, 2.0 * (as.numeric(fit_alt$loglik) - as.numeric(fit_null$loglik)))

  mu_0 <- colMeans(X_core); Z_all <- sweep(X_core, 2L, mu_0, "-")
  S_tot <- if (p_c == 1L) matrix(max(stats::var(as.numeric(Z_all)), 1e-6), 1L, 1L) else stats::cov(Z_all)
  chol_tot <- .s04_ds_safe_chol(S_tot)

  deme_idx <- match(deme_key, u_demes)
  Z_deme <- matrix(0.0, nrow = m_d, ncol = p_c)
  for (di in seq_len(m_d)) Z_deme[di, ] <- colMeans(Z_all[which(deme_idx == di), , drop = FALSE])
  Z_deme <- scale(Z_deme, center = TRUE, scale = FALSE)
  R_within <- Z_all
  has_d <- which(!is.na(deme_idx))
  R_within[has_d, ] <- Z_all[has_d, , drop = FALSE] - Z_deme[deme_idx[has_d], , drop = FALSE]

  S_b <- if (p_c == 1L) matrix(max(stats::var(as.numeric(Z_deme)), 1e-8), 1L, 1L) else stats::cov(Z_deme)
  S_w <- if (p_c == 1L) matrix(max(stats::var(as.numeric(R_within)), 1e-8), 1L, 1L) else stats::cov(R_within)
  chol_b <- .s04_ds_safe_chol(S_b); chol_w <- .s04_ds_safe_chol(S_w)
  W_deme <- tryCatch(Z_deme %*% solve(chol_b), error = function(e) Z_deme)
  C_w <- crossprod(msr_b$V, W_deme)
  # Empirical Moran spatial power spectrum per eigenvector (averaged across traits)
  alpha_k <- pmax(0.0, rowMeans(C_w * C_w))
  if (sum(alpha_k) <= 1e-12) alpha_k <- rep(1.0, nrow(C_w))
  alpha_k <- alpha_k * ((m_d - 1.0) / sum(alpha_k))
  sqrt_ak <- sqrt(alpha_k)
  V_msr <- msr_b$V; k_eig <- ncol(V_msr)

  mn_boot_null <- if (!is.null(fit_null$modelName) && nzchar(fit_null$modelName) && !identical(fit_null$modelName, "pure_EM")) fit_null$modelName else mn_use
  mn_boot_alt <- if (!is.null(fit_alt$modelName) && nzchar(fit_alt$modelName) && !identical(fit_alt$modelName, "pure_EM")) fit_alt$modelName else mn_use

  boot_worker <- function(b) {
    b_seed <- seed_base + as.integer(b); set.seed(b_seed)
    G_b <- matrix(stats::rnorm(k_eig * p_c), nrow = k_eig, ncol = p_c)
    W_star <- V_msr %*% sweep(G_b, 1L, sqrt_ak, "*")
    Z_d_star <- W_star %*% chol_b
    R_star <- matrix(stats::rnorm(n_c * p_c), nrow = n_c, ncol = p_c) %*% chol_w
    Z_b <- R_star
    Z_b[has_d, ] <- Z_d_star[deme_idx[has_d], , drop = FALSE] + R_star[has_d, , drop = FALSE]
    Z_b <- scale(Z_b, center = TRUE, scale = FALSE)
    S_zb <- if (p_c == 1L) matrix(max(stats::var(as.numeric(Z_b)), 1e-8), 1L, 1L) else stats::cov(Z_b)
    X_b <- tryCatch(sweep((Z_b %*% solve(.s04_ds_safe_chol(S_zb))) %*% chol_tot, 2L, mu_0, "+"),
                    error = function(e) sweep(Z_b, 2L, mu_0, "+"))
    bp <- tryCatch(.fit_g_pair(X_b, 1L, as.integer(g_alt), mn_boot_null, mn_boot_alt, has_mclust, b_seed), error = function(e) list(ok = FALSE))
    if (!isTRUE(bp$ok)) return(NA_real_)
    ll1 <- as.numeric(bp$fit_null$loglik); ll2 <- as.numeric(bp$fit_alt$loglik)
    if (!is.finite(ll1) || !is.finite(ll2)) NA_real_ else max(0.0, 2.0 * (ll2 - ll1))
  }

  waves <- unique(c(min(B_eff, 29L), min(B_eff, 79L), B_eff))
  stop_exc <- if (is.finite(alpha) && alpha > 0.0 && alpha < 1.0 && B_eff >= 30L) as.integer(ceiling(alpha * (B_eff + 1.0))) - 1L else Inf
  lrt_boot <- numeric(0); b_prev <- 0L
  for (b_end in waves) {
    if (b_end <= b_prev) next
    b_seq <- seq.int(b_prev + 1L, b_end)
    nw <- if (exists("resolve_packera_workers", mode = "function")) resolve_packera_workers(64L, length(b_seq)) else 1L
    w_res <- if (nw > 1L && exists("packera_mclapply", mode = "function")) packera_mclapply(b_seq, boot_worker, mc.cores = nw, mc.preschedule = FALSE) else lapply(b_seq, boot_worker)
    lrt_boot <- c(lrt_boot, as.numeric(unlist(w_res))); b_prev <- b_end
    if (sum(lrt_boot >= obs_lrt, na.rm = TRUE) >= stop_exc) break
  }
  n_valid <- sum(is.finite(lrt_boot))
  boot_p <- if (n_valid > 0L) (1.0 + sum(lrt_boot >= obs_lrt, na.rm = TRUE)) / (n_valid + 1.0) else 1.0
  list(lrt_stat = round(obs_lrt, 3), p_value = round(boot_p, 4), n_boot_valid = as.integer(n_valid),
       null_model = as.character(fit_null$modelName), alt_model = as.character(fit_alt$modelName),
       boot_method = "spatial_msr_gaussian_field", n_demes = as.integer(m_d))
}

.s04_ds_oof_shrink_lda <- function(X, y_fac, deme_id, n_folds = 5L) {
  n <- nrow(X); p <- ncol(X); lvls <- levels(y_fac); g <- length(lvls)
  u_demes <- unique(deme_id); nf <- min(as.integer(n_folds), length(u_demes))
  if (nf < 2L || g < 2L) return(list(acc = NA_real_, bal_acc = NA_real_))
  # Stratified greedy fold assignment over spatial demes
  d_ord <- u_demes[order(as.integer(table(deme_id)[u_demes]), decreasing = TRUE)]
  fold_d <- stats::setNames(((seq_along(d_ord) - 1L) %% nf) + 1L, d_ord)
  f_vec <- unname(fold_d[deme_id])
  preds <- rep(NA_character_, n)
  for (f in seq_len(nf)) {
    te <- which(f_vec == f); tr <- which(f_vec != f)
    if (length(te) == 0L || length(tr) < g + 2L) next
    y_tr <- y_fac[tr]; if (length(unique(y_tr)) < 2L) next
    X_tr <- X[tr, , drop = FALSE]; X_te <- X[te, , drop = FALSE]
    act_l <- lvls[vapply(lvls, function(lv) sum(y_tr == lv) >= 2L, logical(1L))]
    if (length(act_l) < 2L) next
    mus <- do.call(rbind, lapply(act_l, function(lv) colMeans(X_tr[y_tr == lv, , drop = FALSE])))
    Xc <- X_tr; for (k in seq_along(act_l)) { ix <- which(y_tr == act_l[k]); Xc[ix, ] <- sweep(X_tr[ix, , drop = FALSE], 2L, mus[k, ], "-") }
    S_w <- crossprod(Xc) / max(1.0, nrow(Xc) - length(act_l))
    lam <- 0.25; S_reg <- (1.0 - lam) * S_w + lam * diag(max(1e-6, mean(diag(S_w))), p)
    S_inv <- tryCatch(solve(S_reg + diag(1e-6, p)), error = function(e) diag(1.0 / pmax(diag(S_reg), 1e-4), p))
    sc <- matrix(0.0, nrow = length(te), ncol = length(act_l))
    for (k in seq_along(act_l)) {
      d_k <- sweep(X_te, 2L, mus[k, ], "-")
      sc[, k] <- -0.5 * rowSums((d_k %*% S_inv) * d_k)
    }
    preds[te] <- act_l[max.col(sc, ties.method = "first")]
  }
  ok <- !is.na(preds)
  if (!any(ok)) return(list(acc = NA_real_, bal_acc = NA_real_))
  acc <- mean(preds[ok] == as.character(y_fac[ok]))
  recalls <- vapply(lvls, function(lv) { ix <- which(ok & as.character(y_fac) == lv); if (length(ix) == 0L) NA_real_ else mean(preds[ix] == lv) }, numeric(1L))
  list(acc = acc, bal_acc = mean(recalls, na.rm = TRUE))
}

.s04_ds_pillai <- function(X, y_fac) {
  n <- nrow(X); p <- ncol(X); lvls <- levels(y_fac)
  mu <- colMeans(X); B <- matrix(0.0, p, p); W <- matrix(0.0, p, p)
  for (lv in lvls) {
    ix <- which(y_fac == lv); if (length(ix) == 0L) next
    mk <- colMeans(X[ix, , drop = FALSE]); dm <- mk - mu
    B <- B + length(ix) * tcrossprod(dm)
    dx <- sweep(X[ix, , drop = FALSE], 2L, mk, "-")
    W <- W + crossprod(dx)
  }
  T_mat <- B + W + diag(1e-6, p)
  val <- tryCatch(sum(diag(solve(T_mat, B))), error = function(e) NA_real_)
  if (is.finite(val)) max(0.0, min(as.numeric(min(p, length(lvls) - 1L)), val)) else NA_real_
}

run_step04_stream_a_confirmatory_cda_r <- function(
  df, cda_cols, out_csv = "", env_dir = "data/environmental", n_perm = 199L, seed = 42L, demo = FALSE, db_path = ""
) {
  empty <- data.frame(
    hypothesis_family = character(0), n_groups = integer(0), group_labels = character(0),
    n_specimens = integer(0), n_demes = integer(0), oof_accuracy = numeric(0),
    balanced_accuracy = numeric(0), pillai_trace = numeric(0), perm_p_value = numeric(0),
    stream_a_verdict = character(0), stringsAsFactors = FALSE
  )
  cols_use <- intersect(as.character(cda_cols), names(df))
  if (nrow(df) < 12L || length(cols_use) < 2L) return(empty)
  basal_m <- if (exists(".basal_primary_mask", mode = "function")) .basal_primary_mask(df) else rep(TRUE, nrow(df))
  non_nov <- if (exists(".is_non_novel_s04", mode = "function")) .is_non_novel_s04(df) else rep(TRUE, nrow(df))
  sub_df <- df[which(basal_m & non_nov), , drop = FALSE]
  if (nrow(sub_df) < 12L) return(empty)

  hyp_list <- list()
  # 1. Scale-Free Biological Allopatry
  geo_sub <- .s04_ds_valid_geo_mask(sub_df)
  if (sum(geo_sub) >= 10L && exists("compute_geographic_disjunction_audit", mode = "function")) {
    disj <- tryCatch(compute_geographic_disjunction_audit(sub_df, env_dir = env_dir, db_path = db_path, demo = demo), error = function(e) NULL)
    has_d <- !is.null(disj) && is.data.frame(disj$summary_df) && nrow(disj$summary_df) > 0L && any(isTRUE_v <- as.logical(disj$summary_df$Has_Major_Disjunction) %in% TRUE)
    if (has_d && length(disj$sector_vec) == nrow(sub_df)) {
      sv <- trimws(ifelse(is.na(disj$sector_vec), "", as.character(disj$sector_vec)))
      al_lbl <- rep("", nrow(sub_df))
      al_lbl[nzchar(sv)] <- paste0("Allopatry_", sv[nzchar(sv)])
      al_lbl[!nzchar(sv) & geo_sub] <- "Allopatry_Primary_Range"
      if (sum(table(al_lbl[nzchar(al_lbl)]) >= 5L) >= 2L) hyp_list[["biological_allopatry"]] <- al_lbl
    }
  }
  # 2. Empirical C1/C2 cytotypes
  pl_v <- rep("", nrow(sub_df))
  for (pc in c("voucher_ploidy_level", "ploidy_level")) {
    if (pc %in% names(sub_df)) {
      pv <- trimws(as.character(sub_df[[pc]]))
      ok_t <- if ("ploidy_confidence_tier" %in% names(sub_df)) toupper(trimws(as.character(sub_df$ploidy_confidence_tier))) %in% c("C1", "C2", "DIRECT_COUNT", "EMPIRICAL") else rep(TRUE, nrow(sub_df))
      tk <- !nzchar(pl_v) & !is.na(pv) & nzchar(pv) & ok_t & grepl("^[0-9]+x?$", tolower(pv))
      pl_v[tk] <- paste0("Cytotype_", sub("x$", "", tolower(pv[tk])), "x")
    }
  }
  if (sum(table(pl_v[nzchar(pl_v)]) >= 5L) >= 2L) hyp_list[["cytotype_c1_c2"]] <- pl_v
  # 3. Heterotypic basionyms
  if ("typified_basionym" %in% names(sub_df)) {
    bs <- trimws(as.character(sub_df$typified_basionym)); bs[is.na(bs)] <- ""
    is_het <- if ("concept_synonymy_status" %in% names(sub_df)) !grepl("homotypic", tolower(as.character(sub_df$concept_synonymy_status))) else rep(TRUE, nrow(sub_df))
    bs[!is_het] <- ""
    if (sum(table(bs[nzchar(bs)]) >= 5L) >= 2L) hyp_list[["heterotypic_basionym"]] <- bs
  }
  # 4. Recognized infraspecific taxa (n >= 10 per variety/subspecies)
  if ("infraspecific_taxon" %in% names(sub_df)) {
    iv <- trimws(as.character(sub_df$infraspecific_taxon))
    iv[is.na(iv) | toupper(iv) %in% c("", "NA", "NAN", "NONE", "NULL", "UNKNOWN")] <- ""
    if (sum(table(iv[nzchar(iv)]) >= 10L) >= 2L) hyp_list[["recognized_infraspecific"]] <- iv
  }
  if (length(hyp_list) == 0L) {
    if (nzchar(out_csv)) { dir.create(dirname(out_csv), recursive = TRUE, showWarnings = FALSE); tp <- sprintf("%s.%d.tmp", out_csv, Sys.getpid()); utils::write.csv(empty, tp, row.names = FALSE); file.rename(tp, out_csv) }
    return(empty)
  }

  st_s <- .s04_ds_save_seed(); on.exit(.s04_ds_restore_seed(st_s), add = TRUE)
  set.seed(as.integer(seed))
  X_all <- as.matrix(sub_df[, cols_use, drop = FALSE]); storage.mode(X_all) <- "double"
  for (j in seq_len(ncol(X_all))) { fj <- is.finite(X_all[, j]); if (any(!fj)) X_all[!fj, j] <- if (any(fj)) stats::median(X_all[fj, j]) else 0.0 }
  geo_ok <- .s04_ds_valid_geo_mask(sub_df)
  lat <- if ("decimalLatitude" %in% names(sub_df)) suppressWarnings(as.numeric(sub_df$decimalLatitude)) else rep(NA_real_, nrow(sub_df))
  lon <- if ("decimalLongitude" %in% names(sub_df)) suppressWarnings(as.numeric(sub_df$decimalLongitude)) else rep(NA_real_, nrow(sub_df))
  deme_all <- ifelse(geo_ok, paste0("D_", floor(lat / 0.135), "_", floor(lon / 0.165)), paste0("R_", seq_len(nrow(sub_df))))

  nb <- max(19L, as.integer(n_perm))
  rows <- lapply(names(hyp_list), function(fam) {
    gv <- trimws(as.character(hyp_list[[fam]])); tab <- table(gv[nzchar(gv)]); ok_g <- names(tab[tab >= 5L])
    if (length(ok_g) < 2L) return(NULL)
    ix <- which(gv %in% ok_g); Xh <- X_all[ix, , drop = FALSE]; yh <- factor(gv[ix], levels = sort(ok_g)); dh <- deme_all[ix]
    keep_c <- apply(Xh, 2L, function(v) isTRUE(stats::sd(v) > 1e-8))
    if (sum(keep_c) < 2L) return(NULL)
    Xh <- scale(Xh[, keep_c, drop = FALSE])
    cv <- .s04_ds_oof_shrink_lda(Xh, yh, dh, n_folds = 5L)
    pil_obs <- .s04_ds_pillai(Xh, yh)
    u_d <- sort(unique(dh)); d_lbl <- vapply(u_d, function(dk) names(sort(table(as.character(yh[dh == dk])), decreasing = TRUE))[1L], character(1L))
    d_map_i <- match(dh, u_d)
    perm_mat <- replicate(nb, sample(d_lbl))
    eval_p <- function(b_seq) {
      sum(vapply(b_seq, function(b) {
        yb <- factor(perm_mat[d_map_i, b], levels = levels(yh))
        pb <- .s04_ds_pillai(Xh, yb)
        as.integer(is.finite(pb) && is.finite(pil_obs) && pb >= pil_obs - 1e-12)
      }, integer(1L)))
    }
    nw <- if (nb >= 99L && exists("resolve_packera_workers", mode = "function") && exists("packera_mclapply", mode = "function")) resolve_packera_workers(64L, ceiling(nb / 25L)) else 1L
    ge <- if (nw > 1L) Reduce("+", packera_mclapply(parallel::splitIndices(nb, nw), eval_p, mc.cores = nw)) else eval_p(seq_len(nb))
    pv <- (as.numeric(ge) + 1.0) / (as.numeric(nb) + 1.0)
    verd <- if (is.finite(cv$acc) && cv$acc >= 0.70 && is.finite(cv$bal_acc) && cv$bal_acc >= 0.65 && pv < 0.05) {
      "Morphologically_Diagnosable"
    } else if (is.finite(pv) && pv < 0.05) "Weak_or_Clinal_Shift" else "Morphologically_Cryptic"
    data.frame(
      hypothesis_family = fam, n_groups = length(ok_g), group_labels = paste(sort(ok_g), collapse = ";"),
      n_specimens = length(ix), n_demes = length(u_d), oof_accuracy = round(cv$acc, 4),
      balanced_accuracy = round(cv$bal_acc, 4), pillai_trace = round(pil_obs, 4),
      perm_p_value = round(pv, 4), stream_a_verdict = verd, stringsAsFactors = FALSE
    )
  })
  rows <- Filter(Negate(is.null), rows)
  res_df <- if (length(rows) > 0L) do.call(rbind, rows) else empty
  if (nzchar(out_csv)) {
    dir.create(dirname(out_csv), recursive = TRUE, showWarnings = FALSE)
    tp <- sprintf("%s.%d.tmp", out_csv, Sys.getpid())
    utils::write.csv(res_df, tp, row.names = FALSE)
    file.rename(tp, out_csv)
  }
  res_df
}
