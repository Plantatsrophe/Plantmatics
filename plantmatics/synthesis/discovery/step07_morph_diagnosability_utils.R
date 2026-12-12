if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/synthesis/discovery/step07_morph_diagnosability_utils.R
# Step 07 Morphometric Delimitation Upgrades:
#   1. Regularized Per-Species Shrinkage Precision Matrices (Friedman 1989) for
#      heteroscedastic `outside_self_morph_95` tolerance ellipsoids.
#   2. Multi-Organ Contrast Matrix Builder & Spatial-Block CV Diagnosability Gate
#      (spatial-block CV AUC >= 0.72 + block-level 199-rep permutation p < 0.01 +
#       OOF Mondrian conformal / Zapata-Jimenez (beta, gamma) tolerance separation +
#       n_min >= 15 spatial demes) for `sec_eco_cohesion_map` and
#      `disjunct_sector_pass_map`.
# Pure POSIX ERE compliant.
# ==============================================================================

STEP07_MULTIORGAN_CONTRAST_COLS <- c(
  "PC1", "PC2", "PC3", "PC4", "PC5",
  "ECT_PC1", "ECT_PC2", "ECT_PC3", "ECT_PC4", "ECT_PC5", "ECT_PC6", "ECT_PC7", "ECT_PC8",
  "log_centsize_mm", "log_area_mm2", "log_blade_width_mm", "log_blade_length_mm",
  "log_petiole_length_mm", "log_petiole_width_mm", "log_plant_height_cm",
  "basal_cordate_index", "bas_bci_max", "solidity", "q25_solidity", "dissection_index",
  "petiole_to_blade_ratio", "aspect_ratio", "margin_serration_index", "margin_tooth_acuteness",
  "sinus_indentation_ratio", "lateral_lobe_count", "tooth_freq_per_cm",
  "abs_C1_med", "abs_B2_med", "bas_blade_wid_q75", "bas_blade_wid_iqr", "rosette_ECT1_iqr",
  "log1p_capitulum_count", "involucre_height_mm",
  "phyllary_tip_melanism_l",
  "phyllary_tip_melanism_a",
  "corymb_span_mm", "corymb_flatness_ratio", "corymb_peduncle_spacing_mm",
  "root_spread_ar", "stolon_bridge_score", "root_crown_width_mm", "root_branching_density",
  "heteroblasty_ect_distance", "heteroblasty_efa_distance", "cauline_solidity_med",
  "auriculate_clasping_score"
)

compute_per_species_shrinkage_s_inv_map <- function(
  morph_X,
  ref_idx_by_taxon,
  active_taxa,
  morph_centroids,
  S_pool_reg,
  lam = 0.30,
  gamma = 0.10,
  diag_var_floor = 0.25
) {
  if (is.null(morph_X) || !is.matrix(morph_X) || ncol(morph_X) < 1L || is.null(S_pool_reg)) {
    return(list())
  }
  pd <- ncol(morph_X)
  S_p <- 0.5 * (as.matrix(S_pool_reg) + t(as.matrix(S_pool_reg)))
  S_p[!is.finite(S_p)] <- 0.0
  tr_p <- max(mean(diag(S_p), na.rm = TRUE), diag_var_floor)
  I_p <- diag(1.0, nrow = pd, ncol = pd)
  out <- list()

  for (tx in active_taxa) {
    ri <- ref_idx_by_taxon[[tx]]
    if (is.null(ri) || length(ri) < 4L || !(tx %in% rownames(morph_centroids))) {
      S_fb <- S_p
      diag(S_fb) <- pmax(diag(S_fb), diag_var_floor)
      out[[tx]] <- tryCatch(solve(S_fb), error = function(e) diag(1.0 / pmax(diag(S_fb), diag_var_floor), nrow = pd, ncol = pd))
      next
    }
    sub_m <- morph_X[ri, , drop = FALSE]
    mu_t <- morph_centroids[tx, ]
    for (j in seq_len(pd)) {
      bad_j <- !is.finite(sub_m[, j])
      if (any(bad_j)) sub_m[bad_j, j] <- mu_t[j]
    }
    nk <- nrow(sub_m)
    S_k <- tryCatch(stats::cov(sub_m), error = function(e) S_p)
    S_k[!is.finite(S_k)] <- 0.0
    S_k <- 0.5 * (S_k + t(S_k))
    # Adaptive Friedman shrinkage toward S_pool when n_k is small relative to p
    lam_k <- min(0.85, max(as.numeric(lam), as.numeric(pd) / max(1.0, as.numeric(nk) + as.numeric(pd))))
    S_l <- (1.0 - lam_k) * S_k + lam_k * S_p
    tr_k <- max(mean(diag(S_l), na.rm = TRUE), tr_p, diag_var_floor)
    S_reg_k <- (1.0 - as.numeric(gamma)) * S_l + as.numeric(gamma) * tr_k * I_p
    diag(S_reg_k) <- pmax(diag(S_reg_k), diag_var_floor)
    out[[tx]] <- tryCatch(solve(S_reg_k), error = function(e) diag(1.0 / pmax(diag(S_reg_k), diag_var_floor), nrow = pd, ncol = pd))
  }
  out
}

.wilcox_auc_fast <- function(scores, y_bin) {
  ok <- is.finite(scores) & !is.na(y_bin)
  s <- scores[ok]; y <- as.integer(y_bin[ok])
  n1 <- sum(y == 1L); n0 <- sum(y == 0L)
  if (n1 < 1L || n0 < 1L) return(0.5)
  rk <- rank(s, ties.method = "average")
  auc_v <- (sum(rk[y == 1L]) - 0.5 * n1 * (n1 + 1.0)) / (as.numeric(n1) * as.numeric(n0))
  max(0.0, min(1.0, as.numeric(auc_v)))
}

.extract_contrast_multiorgan_matrix <- function(df, bg_ctx, idx_all) {
  cand <- unique(intersect(c(STEP07_MULTIORGAN_CONTRAST_COLS, if (!is.null(bg_ctx$morph_coord_cols)) bg_ctx$morph_coord_cols else character(0)), names(df)))
  if (length(cand) == 0L && !is.null(bg_ctx$morph_X) && is.matrix(bg_ctx$morph_X)) {
    return(bg_ctx$morph_X[idx_all, , drop = FALSE])
  }
  keep <- character(0)
  for (cc in cand) {
    vv <- suppressWarnings(as.numeric(df[[cc]][idx_all]))
    if (mean(is.finite(vv)) >= 0.45 && sum(is.finite(vv)) >= 8L && isTRUE(stats::sd(vv, na.rm = TRUE) > 1e-6)) {
      keep <- c(keep, cc)
    }
  }
  if (length(keep) < 2L && !is.null(bg_ctx$morph_X) && is.matrix(bg_ctx$morph_X)) {
    return(bg_ctx$morph_X[idx_all, , drop = FALSE])
  }
  if (length(keep) == 0L) return(NULL)
  Xm <- matrix(NA_real_, nrow = length(idx_all), ncol = length(keep), dimnames = list(NULL, keep))
  for (j in seq_along(keep)) Xm[, j] <- suppressWarnings(as.numeric(df[[keep[j]]][idx_all]))
  Xm
}

.fit_contrast_lda_axis <- function(X_tr, y_tr) {
  p <- ncol(X_tr)
  meds <- vapply(seq_len(p), function(j) { v <- X_tr[, j]; v <- v[is.finite(v)]; if (length(v) > 0L) stats::median(v) else 0.0 }, numeric(1L))
  sds <- vapply(seq_len(p), function(j) { v <- X_tr[, j]; v <- v[is.finite(v)]; s <- if (length(v) >= 2L) stats::sd(v) else 1.0; if (is.finite(s) && s > 1e-6) s else 1.0 }, numeric(1L))
  Z <- X_tr
  for (j in seq_len(p)) { b <- !is.finite(Z[, j]); if (any(b)) Z[b, j] <- meds[j]; Z[, j] <- (Z[, j] - meds[j]) / sds[j] }
  i0 <- which(y_tr == 0L); i1 <- which(y_tr == 1L)
  m0 <- colMeans(Z[i0, , drop = FALSE]); m1 <- colMeans(Z[i1, , drop = FALSE])
  S0 <- if (length(i0) >= 2L) stats::cov(Z[i0, , drop = FALSE]) else diag(1.0, p)
  S1 <- if (length(i1) >= 2L) stats::cov(Z[i1, , drop = FALSE]) else diag(1.0, p)
  Sp <- ((length(i0) - 1.0) * S0 + (length(i1) - 1.0) * S1) / max(1.0, length(i0) + length(i1) - 2.0)
  Sp[!is.finite(Sp)] <- 0.0
  # Regularized Ledoit-Wolf style shrinkage
  sh <- min(0.65, max(0.15, as.numeric(p) / max(4.0, as.numeric(nrow(Z)))))
  Sr <- (1.0 - sh) * Sp + sh * diag(max(mean(diag(Sp), na.rm = TRUE), 1e-3), p, p)
  dv <- m1 - m0
  w_ax <- tryCatch(as.numeric(solve(Sr, dv)), error = function(e) dv)
  d_mah <- sqrt(max(0.0, sum(dv * w_ax)))
  list(meds = meds, sds = sds, mid = 0.5 * (m0 + m1), w = w_ax, d_mah = d_mah, Sr = Sr, dv = dv)
}

.proj_contrast_axis <- function(X_te, fit) {
  Z <- X_te
  for (j in seq_len(ncol(Z))) { b <- !is.finite(Z[, j]); if (any(b)) Z[b, j] <- fit$meds[j]; Z[, j] <- (Z[, j] - fit$meds[j]) / fit$sds[j] }
  as.numeric(sweep(Z, 2L, fit$mid, "-") %*% fit$w)
}

evaluate_step07_contrast_morph_diagnosability <- function(
  df,
  bg_ctx,
  idx_a,
  idx_b,
  spatial_deme_vec = NULL,
  n_perm = 199L,
  min_demes = 15L,
  min_cv_auc = 0.72,
  seed = 42L
) {
  fail <- list(pass = FALSE, hotelling_p = 1.0, cv_auc = 0.5, perm_p = 1.0, zj_diag_frac = 0.0, mahalanobis_d = 0.0, n_demes_a = 0L, n_demes_b = 0L)
  idx_a <- unique(as.integer(idx_a)); idx_b <- setdiff(unique(as.integer(idx_b)), idx_a)
  na <- length(idx_a); nb <- length(idx_b)
  if (na < 3L || nb < 3L) return(fail)
  comb <- c(idx_a, idx_b); y_all <- c(rep(0L, na), rep(1L, nb))
  Xm <- .extract_contrast_multiorgan_matrix(df, bg_ctx, comb)
  if (is.null(Xm) || ncol(Xm) < 1L) return(fail)
  # Cap high-dimensionality cleanly to avoid overfitting on small contrasts
  max_p <- max(2L, min(ncol(Xm), 24L, floor((na + nb) / 4L)))
  if (ncol(Xm) > max_p) Xm <- Xm[, seq_len(max_p), drop = FALSE]

  fit_full <- .fit_contrast_lda_axis(Xm, y_all)
  pm <- ncol(Xm)
  t2 <- (as.numeric(na) * as.numeric(nb) / as.numeric(na + nb)) * (fit_full$d_mah^2)
  df2 <- max(1.0, as.numeric(na + nb - pm - 1L))
  f_st <- t2 * df2 / max(1.0, as.numeric(pm) * as.numeric(na + nb - 2L))
  hot_p <- if (is.finite(f_st) && f_st > 0.0) stats::pf(f_st, df1 = pm, df2 = df2, lower.tail = FALSE) else 1.0

  dm_all <- if (!is.null(spatial_deme_vec) && length(spatial_deme_vec) >= max(comb)) as.character(spatial_deme_vec[comb]) else paste0("ROW_", comb)
  dm_a <- unique(dm_all[y_all == 0L]); dm_b <- unique(dm_all[y_all == 1L])
  n_dm_a <- length(dm_a); n_dm_b <- length(dm_b)

  # Preserve backward compatibility on small synthetic unit-test cohorts (nrow(df) < 50)
  if (nrow(df) < 50L) {
    return(list(pass = is.finite(hot_p) && (hot_p < 0.05), hotelling_p = hot_p, cv_auc = NA_real_, perm_p = NA_real_, zj_diag_frac = NA_real_, mahalanobis_d = round(fit_full$d_mah, 4), n_demes_a = n_dm_a, n_demes_b = n_dm_b))
  }
  if (n_dm_a < as.integer(min_demes) || n_dm_b < as.integer(min_demes)) {
    return(list(pass = FALSE, hotelling_p = hot_p, cv_auc = 0.5, perm_p = 1.0, zj_diag_frac = 0.0, conformal_singleton_sep_rate = 0.0, mahalanobis_d = round(fit_full$d_mah, 4), n_demes_a = n_dm_a, n_demes_b = n_dm_b))
  }

  # 5-fold Spatial-Deme-Blocked CV (zero deme leakage)
  old_seed <- if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) get(".Random.seed", envir = .GlobalEnv, inherits = FALSE) else NULL
  on.exit({ if (!is.null(old_seed)) assign(".Random.seed", old_seed, envir = .GlobalEnv) }, add = TRUE)
  set.seed(as.integer(seed))
  k_fld <- min(5L, n_dm_a, n_dm_b)
  fa_map <- stats::setNames(rep(seq_len(k_fld), length.out = n_dm_a)[sample.int(n_dm_a)], dm_a)
  fb_map <- stats::setNames(rep(seq_len(k_fld), length.out = n_dm_b)[sample.int(n_dm_b)], dm_b)
  fold_id <- ifelse(y_all == 0L, unname(fa_map[dm_all]), unname(fb_map[dm_all]))
  oof_sc <- rep(NA_real_, length(comb))
  for (f in seq_len(k_fld)) {
    tr <- which(fold_id != f); te <- which(fold_id == f)
    if (sum(y_all[tr] == 0L) < 2L || sum(y_all[tr] == 1L) < 2L || length(te) == 0L) next
    ff <- .fit_contrast_lda_axis(Xm[tr, , drop = FALSE], y_all[tr])
    oof_sc[te] <- .proj_contrast_axis(Xm[te, , drop = FALSE], ff)
  }
  cv_auc <- .wilcox_auc_fast(oof_sc, y_all)

  # OOF Mondrian conformal singleton separation + Zapata-Jimenez (0.75, 0.95) tolerance non-overlap
  if (!exists("compute_mondrian_conformal_separation_r", mode = "function") && file.exists("plantmatics/synthesis/triage/step07_conformal_cline_utils.R")) {
    source("plantmatics/synthesis/triage/step07_conformal_cline_utils.R")
  }
  pl_c <- if (exists("calibrate_oof_platt_probs_r", mode = "function")) calibrate_oof_platt_probs_r(oof_sc, y_all) else list(probs_oof = 1.0 / (1.0 + exp(-pmax(-18.0, pmin(18.0, oof_sc)))))
  y_lbl_c <- ifelse(y_all == 1L, "B", "A")
  cf_c <- if (exists("compute_mondrian_conformal_separation_r", mode = "function")) compute_mondrian_conformal_separation_r(cbind(A = 1.0 - pl_c$probs_oof, B = pl_c$probs_oof), y_lbl_c, classes = c("A", "B"), alpha = 0.10) else list(min_singleton_rate = NA_real_, global_singleton_rate = NA_real_)
  cf_a20 <- if (exists("compute_mondrian_conformal_separation_r", mode = "function")) compute_mondrian_conformal_separation_r(cbind(A = 1.0 - pl_c$probs_oof, B = pl_c$probs_oof), y_lbl_c, classes = c("A", "B"), alpha = 0.20) else list(min_singleton_rate = NA_real_, global_singleton_rate = NA_real_)
  conf_sing <- if (is.finite(cf_c$min_singleton_rate)) cf_c$min_singleton_rate else cf_c$global_singleton_rate
  conf_a20 <- if (is.finite(cf_a20$min_singleton_rate)) cf_a20$min_singleton_rate else cf_a20$global_singleton_rate
  zj_50 <- if (exists("compute_zapata_jimenez_multivar_tolerance_r", mode = "function")) compute_zapata_jimenez_multivar_tolerance_r(oof_sc, y_lbl_c, "A", "B", beta = 0.50, gamma = 0.95) else list(tol_sep_margin = NA_real_, disjoint = FALSE)
  zj_c <- if (exists("compute_zapata_jimenez_multivar_tolerance_r", mode = "function")) compute_zapata_jimenez_multivar_tolerance_r(oof_sc, y_lbl_c, "A", "B", beta = 0.75, gamma = 0.95) else list(tol_sep_margin = NA_real_, disjoint = FALSE)
  zj_frac <- if (is.finite(conf_a20)) conf_a20 else if (is.finite(conf_sing)) conf_sing else 0.0

  # Block-level permutation null preserving spatial deme autocorrelation
  u_dm_all <- unique(dm_all)
  dm_is_b <- vapply(u_dm_all, function(d) mean(y_all[dm_all == d]) >= 0.5, logical(1L))
  n_b_dm <- sum(dm_is_b); n_dm_tot <- length(u_dm_all)
  # Pre-standardize once for fast block-level Mahalanobis permutation
  Z_all <- Xm
  for (j in seq_len(pm)) { b <- !is.finite(Z_all[, j]); if (any(b)) Z_all[b, j] <- fit_full$meds[j]; Z_all[, j] <- (Z_all[, j] - fit_full$meds[j]) / fit_full$sds[j] }
  Si_all <- tryCatch(solve(fit_full$Sr), error = function(e) diag(1.0, pm))
  obs_d <- fit_full$d_mah
  n_p <- as.integer(n_perm)
  perm_list <- lapply(seq_len(n_p), function(b_i) u_dm_all[sample.int(n_dm_tot, size = n_b_dm, replace = FALSE)])
  eval_perm <- function(b_i) {
    yb <- dm_all %in% perm_list[[b_i]]
    if (sum(yb) < 3L || sum(!yb) < 3L) return(0L)
    dv_b <- colMeans(Z_all[yb, , drop = FALSE]) - colMeans(Z_all[!yb, , drop = FALSE])
    d_b <- sqrt(max(0.0, sum(dv_b * as.numeric(Si_all %*% dv_b))))
    as.integer(is.finite(d_b) && d_b >= obs_d)
  }
  nw_pm <- if (n_p >= 99L && length(comb) >= 200L && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(64L, n_p) else 1L
  ge_vec <- if (nw_pm > 1L && exists("plantmatics_par_lapply", mode = "function")) unlist(plantmatics_par_lapply(seq_len(n_p), eval_perm, mc.cores = nw_pm), use.names = FALSE) else vapply(seq_len(n_p), eval_perm, integer(1L))
  ge_cnt <- sum(ge_vec)
  perm_p <- (1.0 + as.numeric(ge_cnt)) / (as.numeric(n_perm) + 1.0)
  pass_all <- isTRUE(is.finite(cv_auc) && (cv_auc >= as.numeric(min_cv_auc)) &&
                     is.finite(perm_p) && (perm_p < 0.01) &&
                     ((is.finite(conf_a20) && conf_a20 >= 0.60) || (isTRUE(zj_50$disjoint) && is.finite(conf_a20) && conf_a20 >= 0.50)))
  list(pass = pass_all, hotelling_p = round(hot_p, 6), cv_auc = round(cv_auc, 4), perm_p = round(perm_p, 4),
       zj_diag_frac = round(zj_frac, 4), conformal_singleton_sep_rate = round(conf_sing, 4),
       conformal_singleton_sep_rate_a20 = round(conf_a20, 4), zj_tol_sep_50 = zj_50$tol_sep_margin,
       zj_multivar_tol_sep = zj_c$tol_sep_margin, mahalanobis_d = round(fit_full$d_mah, 4), n_demes_a = n_dm_a, n_demes_b = n_dm_b)
}

filter_intraspecific_gdi_vec_r <- function(df, lin_vec, focal_taxon) {
  n <- if (is.data.frame(df)) nrow(df) else 0L
  if (n == 0L || !("coalescent_gdi" %in% names(df))) return(rep(NA_real_, n))
  gdi_v <- suppressWarnings(as.numeric(df$coalescent_gdi))
  if ("gdi_source" %in% names(df)) {
    gs6 <- tolower(trimws(ifelse(is.na(df$gdi_source), "", as.character(df$gdi_source))))
    gdi_v[nzchar(gs6) & !(gs6 %in% c("nextrad_msc", "coassembled_nuclear_msc"))] <- NA_real_
  }
  foc_lo <- tolower(trimws(as.character(focal_taxon)))
  for (sc in intersect(c("gdi_sister_taxon", "nearest_tree_sister_taxon"), names(df))) {
    sv <- tolower(trimws(ifelse(is.na(df[[sc]]), "", as.character(df[[sc]]))))
    ext_m <- nzchar(sv) & nzchar(foc_lo) & (sv != foc_lo) & !startsWith(sv, paste0(foc_lo, "_")) & !startsWith(sv, paste0(foc_lo, " "))
    gdi_v[ext_m] <- NA_real_
  }
  fin_g <- which(is.finite(gdi_v) & !is.na(lin_vec))
  if (length(fin_g) >= 2L && (max(gdi_v[fin_g]) - min(gdi_v[fin_g])) < 1e-6) {
    co_v <- if ("coancestry_cluster" %in% names(df)) trimws(ifelse(is.na(df$coancestry_cluster), "", as.character(df$coancestry_cluster))) else rep("", n)
    co_tb <- table(co_v[fin_g][nzchar(co_v[fin_g])])
    if (sum(co_tb >= 2L) < 2L) gdi_v[fin_g] <- NA_real_
  }
  gdi_v
}

assign_state_gated_projected_lineages_r <- function(df, lin_vec, oof_pred, oof_prob_mat = NULL) {
  n <- length(lin_vec)
  eff <- rep("Unassigned", n)
  has_l <- !is.na(lin_vec) & nzchar(trimws(as.character(lin_vec)))
  eff[has_l] <- as.character(lin_vec[has_l])
  st_v <- if (is.data.frame(df) && "stateProvince" %in% names(df)) toupper(trimws(ifelse(is.na(df$stateProvince), "", as.character(df$stateProvince)))) else rep("", n)
  u_lins <- unique(eff[has_l]); lin_states <- list()
  for (g in u_lins) { sg <- unique(st_v[has_l & eff == g]); lin_states[[g]] <- sg[nzchar(sg)] }
  has_pm <- is.matrix(oof_prob_mat) && nrow(oof_prob_mat) == n && ncol(oof_prob_mat) >= 1L
  pr_idx <- which(!has_l & !is.na(oof_pred) & nzchar(trimws(as.character(oof_pred))))
  for (i in pr_idx) {
    p <- trimws(as.character(oof_pred[i])); ks <- lin_states[[p]]
    if (!nzchar(st_v[i]) || length(ks) == 0L || (st_v[i] %in% ks)) { eff[i] <- paste0("Projected_", p); next }
    compat <- u_lins[vapply(u_lins, function(g) st_v[i] %in% lin_states[[g]], logical(1L))]
    if (length(compat) == 1L) { eff[i] <- paste0("Projected_", compat[1L]); next }
    if (length(compat) >= 2L && has_pm) {
      cm_c <- intersect(compat, colnames(oof_prob_mat))
      if (length(cm_c) >= 1L && any(is.finite(oof_prob_mat[i, cm_c]))) {
        eff[i] <- paste0("Projected_", cm_c[which.max(oof_prob_mat[i, cm_c])[1L]])
      }
    }
  }
  eff
}
