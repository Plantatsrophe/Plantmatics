if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/morphometrics/authority/auth_oof_cda_audit.R
# Step 03 basal OTU median reconciliation and Step 04 OOF CDA/self-ellipsoid audit helpers
# ==============================================================================

# ==============================================================================
# LEVEL 1: WITHIN-PLANT BASAL ROSETTE & CAULINE FALLBACK OTU MEDIAN RECONCILIATION
# ==============================================================================

# Reconciles Step 03 specimen-level OTU basal medians (unweighted across clean basal rosette
# leaves; cauline leaves excluded whenever >= 1 basal leaf exists) and 75th-percentile petiole/blade
# architecture traits. Short-circuits when aggregate_step03_otu_medians_fast() already populated all fields.
reconcile_step03_basal_otu_medians <- function(specimen_df, closed_leaf_df, all_harm_cols = character(0), sym_names = character(0)) {
  if (is.null(specimen_df) || is.null(closed_leaf_df) || nrow(specimen_df) == 0L || nrow(closed_leaf_df) == 0L) return(specimen_df)
  if (isTRUE(attr(specimen_df, "step03_fast_aggregated"))) return(specimen_df)
  if (!exists("aggregate_step03_otu_medians_fast", mode = "function")) {
    if (exists("plantmatics_source_once", mode = "function")) plantmatics_source_once("plantmatics/morphometrics/efa_ect/fourier_parallel_utils.R", "aggregate_step03_otu_medians_fast")
    else if (file.exists("plantmatics/morphometrics/efa_ect/fourier_parallel_utils.R")) source("plantmatics/morphometrics/efa_ect/fourier_parallel_utils.R")
  }
  orig_cols <- names(closed_leaf_df)
  for (mc in c("scientificName", "species_raw")) if (!(mc %in% orig_cols)) closed_leaf_df[[mc]] <- NA_character_
  if (!("plant_individual_id" %in% orig_cols)) closed_leaf_df$plant_individual_id <- 0L
  use_harm <- intersect(unique(c(all_harm_cols, sym_names)), orig_cols)
  fast_df <- aggregate_step03_otu_medians_fast(closed_leaf_df, use_harm, intersect(sym_names, use_harm))
  if (nrow(fast_df) == 0L) return(specimen_df)
  pid_fn <- function(d) if ("plant_individual_id" %in% names(d)) ifelse(is.na(d$plant_individual_id), 0L, as.integer(d$plant_individual_id)) else rep(0L, nrow(d))
  idx <- match(paste(as.character(specimen_df$catalogNumber), pid_fn(specimen_df), sep = "__"), paste(as.character(fast_df$catalogNumber), pid_fn(fast_df), sep = "__"))
  skip_c <- c("catalogNumber", "plant_individual_id", setdiff(c("scientificName", "species_raw", "determiner_tier", "authority_weight"), orig_cols))
  for (cl in setdiff(intersect(names(specimen_df), names(fast_df)), skip_c)) {
    vals <- fast_df[[cl]][idx]; ok_v <- !is.na(vals); if (any(ok_v)) specimen_df[[cl]][ok_v] <- vals[ok_v]
  }
  specimen_df
}

# ==============================================================================
# STEP 04 MODULAR OOF CDA & AUDIT HELPERS
# ==============================================================================
.balance_cda_class_weights <- function(y_a, eff_weight, g_levels, cap_ref_n = 10.0) {
  w <- pmax(1e-6, as.numeric(eff_weight))
  if (length(g_levels) < 2L || length(w) == 0L) return(w)
  nk <- vapply(g_levels, function(gk) sum(y_a == gk), integer(1))
  sk <- vapply(g_levels, function(gk) sum(w[y_a == gk]), numeric(1))
  ok <- which(nk > 0L & sk > 0.0)
  if (length(ok) < 2L || (max(sk[ok]) / max(min(sk[ok]), 1e-6)) <= 2.0) return(w)
  cap_prop <- pmin(1.0, as.numeric(nk[ok]) / max(1.0, as.numeric(cap_ref_n)))
  base_s <- sum(w) / max(sum(cap_prop), 1.0)
  w_out <- w
  for (idx_k in ok) {
    mk <- which(y_a == g_levels[idx_k])
    tgt_s <- base_s * pmin(1.0, as.numeric(nk[idx_k]) / max(1.0, as.numeric(cap_ref_n)))
    w_out[mk] <- w[mk] * (tgt_s / sk[idx_k])
  }
  w_out
}

.build_step04_sympatric_matrix <- function(coords_df, active_idx, y_a, g_levels, buffer_km = 350.0) {
  n_all <- if (!is.null(coords_df) && is.data.frame(coords_df)) nrow(coords_df) else 0L
  G <- length(g_levels)
  if (n_all == 0L || G < 2L) return(NULL)
  st_raw <- if ("stateProvince" %in% names(coords_df)) toupper(trimws(ifelse(is.na(coords_df$stateProvince), "", as.character(coords_df$stateProvince)))) else rep("", n_all)
  is_cent <- if ("is_centroid_or_inst_coord" %in% names(coords_df)) (!is.na(coords_df$is_centroid_or_inst_coord) & as.logical(coords_df$is_centroid_or_inst_coord)) else rep(FALSE, n_all)
  lat_v <- if ("decimalLatitude" %in% names(coords_df)) suppressWarnings(as.numeric(coords_df$decimalLatitude)) else if ("latitude" %in% names(coords_df)) suppressWarnings(as.numeric(coords_df$latitude)) else rep(NA_real_, n_all)
  lon_v <- if ("decimalLongitude" %in% names(coords_df)) suppressWarnings(as.numeric(coords_df$decimalLongitude)) else if ("longitude" %in% names(coords_df)) suppressWarnings(as.numeric(coords_df$longitude)) else rep(NA_real_, n_all)
  lat_v[is_cent] <- NA_real_; lon_v[is_cent] <- NA_real_
  has_any_geo <- any(nzchar(st_raw)) || any(is.finite(lat_v) & is.finite(lon_v))
  if (!has_any_geo) return(NULL)
  r_rad <- pi / 180.0
  has_obs_ll <- is.finite(lat_v) & is.finite(lon_v)
  no_obs_geo <- (!nzchar(st_raw)) & !has_obs_ll
  use_ms <- requireNamespace("matrixStats", quietly = TRUE)
  eval_sym_k <- function(k) {
    ak <- active_idx[y_a == g_levels[k]]
    st_k <- unique(st_raw[ak][nzchar(st_raw[ak])])
    ll_k <- ak[has_obs_ll[ak]]
    if (length(st_k) == 0L && length(ll_k) == 0L) return(rep(TRUE, n_all))
    pk <- no_obs_geo
    if (length(st_k) > 0L) pk[nzchar(st_raw) & (st_raw %in% st_k)] <- TRUE
    rem_ll <- which(!pk & has_obs_ll)
    if (length(rem_ll) > 0L && length(ll_k) > 0L) {
      ll_u <- ll_k[!duplicated(paste0(lat_v[ll_k], "_", lon_v[ll_k]))]
      d_min <- if (exists("packera_haversine_km", mode = "function")) {
        dm_m <- packera_haversine_km(lat_v[rem_ll], lon_v[rem_ll], lat_v[ll_u], lon_v[ll_u], pairwise = TRUE, earth_radius_km = 6371.0)
        if (use_ms) matrixStats::rowMins(dm_m, na.rm = TRUE) else apply(dm_m, 1L, min, na.rm = TRUE)
      } else {
        la1 <- lat_v[rem_ll] * r_rad; lo1 <- lon_v[rem_ll] * r_rad; la2 <- lat_v[ll_u] * r_rad; lo2 <- lon_v[ll_u] * r_rad
        a_m <- sin(outer(la1, la2, "-") / 2.0)^2 + outer(cos(la1), cos(la2), "*") * sin(outer(lo1, lo2, "-") / 2.0)^2
        a_min <- if (use_ms) matrixStats::rowMins(a_m, na.rm = TRUE) else apply(a_m, 1L, min, na.rm = TRUE)
        2.0 * 6371.0 * asin(sqrt(pmin(pmax(a_min, 0.0), 1.0)))
      }
      pk[rem_ll[is.finite(d_min) & (d_min <= buffer_km)]] <- TRUE
    }
    if (length(ll_k) == 0L && length(rem_ll) > 0L && !any(nzchar(st_raw[rem_ll]))) pk[rem_ll] <- TRUE
    pk
  }
  n_ws <- if (G >= 4L && n_all >= 200L && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(64L, G) else 1L
  cols_p <- if (n_ws > 1L && exists("plantmatics_par_lapply", mode = "function")) plantmatics_par_lapply(seq_len(G), eval_sym_k, mc.cores = n_ws) else lapply(seq_len(G), eval_sym_k)
  plaus <- do.call(cbind, cols_p); colnames(plaus) <- g_levels
  plaus
}

.compute_oof_cda_and_self_ellipsoid <- function(
  X_proj, active_idx, y_a, w_a, g_levels, group_means, S_reg, grouping_col_all,
  predicted_taxon_all, posterior_prob_all, coords_df = NULL, intraspecific_mode = FALSE,
  deme_radius_km = 10.0, Z_all_full = NULL, centroids_full = NULL, post_probs = NULL,
  X_cand = NULL, allow_supervised_f = FALSE, X_raw_obs = NULL
) {
  n_all <- nrow(X_proj); p <- max(1L, ncol(X_proj)); G <- length(g_levels); N_a <- length(active_idx)
  self_d2 <- rep(NA_real_, n_all); self_df <- rep(as.integer(p), n_all); self_neff <- rep(NA_real_, n_all)
  oof_prob <- rep(NA_real_, n_all); cl_thr_vec <- rep(NA_real_, n_all); oof_fold_all <- rep(-1L, n_all)
  cl_map <- stats::setNames(rep(NA_real_, G), g_levels); given_prob <- rep(NA_real_, n_all)
  sym_best_tx <- rep(NA_character_, n_all); sym_post_p <- rep(NA_real_, n_all)
  sym_bf_vec <- rep(NA_real_, n_all); sym_gold_d2 <- rep(NA_real_, n_all); sym_can_d2 <- rep(NA_real_, n_all)
  S_inv <- tryCatch(solve(S_reg), error = function(e) diag(1.0 / pmax(diag(S_reg), 1e-5), nrow = p, ncol = p))
  sub_coords <- if (!is.null(coords_df) && is.data.frame(coords_df) && N_a > 0L && nrow(coords_df) >= max(active_idx)) coords_df[active_idx, , drop = FALSE] else NULL
  deme_vec <- if (N_a > 0L) build_taxon_blind_gathering_deme_folds(sub_coords, n_obs = N_a, deme_radius_km = deme_radius_km) else integer(0)

  # 1. Leave-one-deme-out within-taxon Mahalanobis tolerance distance (Zapata & Jimenez 2012)
  sum_w_g <- stats::setNames(numeric(G), g_levels); neff_g <- stats::setNames(rep(1.0, G), g_levels)
  sum_wx_g <- matrix(0.0, nrow = G, ncol = p, dimnames = list(g_levels, colnames(X_proj)))
  n_act_g <- stats::setNames(integer(G), g_levels); act_pos_map <- rep(NA_integer_, n_all); act_pos_map[active_idx] <- seq_along(active_idx)
  w_a_pos <- if (N_a > 0L) pmax(1e-6, as.numeric(w_a)) else numeric(0)
  for (k in seq_len(G)) {
    mk <- which(y_a == g_levels[k]); n_act_g[k] <- length(mk)
    if (length(mk) > 0L) {
      wk <- w_a_pos[mk]; sum_w_g[k] <- sum(wk); sum_wx_g[k, ] <- colSums(X_proj[active_idx[mk], , drop = FALSE] * wk)
      neff_g[k] <- max(1.0, (sum(wk)^2) / max(sum(wk^2), 1e-12))
    } else { sum_wx_g[k, ] <- group_means[k, ]; sum_w_g[k] <- 1.0 }
  }

  grp_chr <- as.character(grouping_col_all); D2_obs_pre <- NULL
  if (exists("compute_observed_subset_lodo_d2_r", mode = "function")) {
    obs_lodo <- compute_observed_subset_lodo_d2_r(
      X_proj = X_proj, X_raw_obs = X_raw_obs, active_idx = active_idx, y_a = y_a, w_a = w_a,
      g_levels = g_levels, group_means = group_means, S_reg = S_reg,
      grouping_col_all = grp_chr, deme_vec = deme_vec, neff_g = neff_g
    )
    self_d2 <- obs_lodo$self_d2; self_df <- obs_lodo$self_df; self_neff <- obs_lodo$self_neff; D2_obs_pre <- obs_lodo$D2_obs_mat
  } else {
    ki_all <- match(grp_chr, g_levels); ok_s <- which(!is.na(ki_all))
    if (length(ok_s) > 0L) {
      ki_s <- ki_all[ok_s]; ap_s <- act_pos_map[ok_s]
      mu_s <- group_means[ki_s, , drop = FALSE]; neff_s <- as.numeric(neff_g[ki_s])
      for (pos_s in which(!is.na(ap_s) & (n_act_g[ki_s] >= 3L))) {
        ki <- ki_s[pos_s]; ap <- ap_s[pos_s]; mk <- which(y_a == g_levels[ki])
        same_dm <- mk[deme_vec[mk] == deme_vec[ap]]; rem_mk <- setdiff(mk, same_dm)
        if (length(rem_mk) >= 2L && sum(w_a_pos[rem_mk]) > 1e-8) {
          wr <- w_a_pos[rem_mk]; mu_s[pos_s, ] <- colSums(X_proj[active_idx[rem_mk], , drop = FALSE] * wr) / sum(wr)
          neff_s[pos_s] <- max(1.0, (sum(wr)^2) / max(sum(wr^2), 1e-12))
        } else {
          rw_l <- as.numeric(sum_w_g[ki]) - w_a_pos[ap]
          if (rw_l > 1e-8) mu_s[pos_s, ] <- (sum_wx_g[ki, ] - X_proj[ok_s[pos_s], ] * w_a_pos[ap]) / rw_l
          neff_s[pos_s] <- max(1.0, neff_s[pos_s] - 1.0)
        }
      }
      dv_s <- X_proj[ok_s, , drop = FALSE] - mu_s
      raw_d2 <- pmax(0.0, rowSums((dv_s %*% S_inv) * dv_s))
      self_d2[ok_s] <- round(raw_d2 / (1.0 + 1.0 / pmax(1.0, neff_s)), 4); self_neff[ok_s] <- round(neff_s, 3)
    }
  }

  P_oof_full <- matrix(NA_real_, nrow = n_all, ncol = G, dimnames = list(NULL, g_levels))
  D2_gold_mat <- NULL; D2_can_mat <- NULL
  # 2. Deme-blocked Out-of-Fold CDA Posteriors (with fold-internal supervised ANOVA-F selection) & Confident Learning Thresholds
  if (!isTRUE(intraspecific_mode) && G >= 2L && N_a >= (G + 2L) && !all(grepl("^Morphotype_K", g_levels))) {
    X_a <- X_proj[active_idx, , drop = FALSE]; y_fac <- factor(y_a, levels = g_levels)
    use_fold_fs <- !is.null(X_cand) && is.matrix(X_cand) && nrow(X_cand) == n_all && ncol(X_cand) >= 2L && isTRUE(allow_supervised_f) && exists("select_morphometric_subspace", mode = "function")
    raw_pc_vars_c <- if (use_fold_fs) attr(X_cand, "raw_pc_variances") else NULL
    if (N_a >= 40L && length(unique(deme_vec)) > 5L) {
      u_dm <- unique(deme_vec); k_oof <- min(5L, length(u_dm))
      ord_dm <- u_dm[order(tabulate(match(deme_vec, u_dm)), decreasing = TRUE)]
      fold_vec <- ((match(deme_vec, ord_dm) - 1L) %% k_oof)
      for (k in seq_len(G)) {
        ik <- which(as.integer(y_fac) == k)
        if (length(ik) >= 2L && length(unique(fold_vec[ik])) < 2L) fold_vec[ik] <- (seq_along(ik) - 1L) %% min(k_oof, length(ik))
      }
    } else {
      fold_vec <- as.integer(factor(deme_vec)) - 1L
      for (k in seq_len(G)) {
        ik <- which(as.integer(y_fac) == k)
        if (length(unique(fold_vec[ik])) < 2L && length(ik) >= 2L) fold_vec[ik] <- max(fold_vec, na.rm = TRUE) + seq_along(ik)
      }
    }
    oof_fold_all[active_idx] <- as.integer(fold_vec); u_folds <- sort(unique(fold_vec))
    P_oof_act <- matrix(1.0 / G, nrow = N_a, ncol = G, dimnames = list(NULL, g_levels))
    D2_oof_act <- matrix(NA_real_, nrow = N_a, ncol = G, dimnames = list(NULL, g_levels))
    priors <- rep(1.0 / G, G)

    oof_chunk_fn <- function(fids) {
      idx_o <- integer(0); p_list <- list(); d_list <- list(); b_cnt <- 0L
      for (fid in fids) {
        te <- which(fold_vec == fid); tr <- which(fold_vec != fid)
        if (length(tr) < G) tr <- setdiff(seq_len(N_a), te[1L])
        y_tr <- y_fac[tr]
        if (use_fold_fs) {
          Xc_tr <- X_cand[active_idx[tr], , drop = FALSE]; Xc_te <- X_cand[active_idx[te], , drop = FALSE]
          med_c <- apply(Xc_tr, 2L, stats::median, na.rm = TRUE); med_c[!is.finite(med_c)] <- 0.0
          for (jc in seq_len(ncol(Xc_tr))) {
            bt <- !is.finite(Xc_tr[, jc]); if (any(bt)) Xc_tr[bt, jc] <- med_c[jc]
            be <- !is.finite(Xc_te[, jc]); if (any(be)) Xc_te[be, jc] <- med_c[jc]
          }
          if (!is.null(raw_pc_vars_c)) attr(Xc_tr, "raw_pc_variances") <- raw_pc_vars_c
          aux_tr <- if (!is.null(sub_coords)) sub_coords[tr, , drop = FALSE] else NULL
          sel_f <- tryCatch(suppressMessages(select_morphometric_subspace(Xc_tr, group_vec = as.character(y_tr), aux_df = aux_tr, allow_supervised_f = TRUE)), error = function(e) colnames(X_a))
          sel_f <- intersect(sel_f, colnames(Xc_tr))
          if (length(sel_f) < 2L) sel_f <- colnames(Xc_tr)[seq_len(min(2L, ncol(Xc_tr)))]
          X_tr_raw <- Xc_tr[, sel_f, drop = FALSE]; X_te_raw <- Xc_te[, sel_f, drop = FALSE]
        } else {
          X_tr_raw <- X_a[tr, , drop = FALSE]; X_te_raw <- X_a[te, , drop = FALSE]
        }
        p_f <- ncol(X_tr_raw); mu_sc <- colMeans(X_tr_raw, na.rm = TRUE); mu_sc[!is.finite(mu_sc)] <- 0.0
        for (jc in seq_len(p_f)) {
          bt <- !is.finite(X_tr_raw[, jc]); if (any(bt)) X_tr_raw[bt, jc] <- mu_sc[jc]
          be <- !is.finite(X_te_raw[, jc]); if (any(be)) X_te_raw[be, jc] <- mu_sc[jc]
        }
        sd_sc <- apply(X_tr_raw, 2L, stats::sd); sd_sc[!is.finite(sd_sc) | sd_sc <= 1e-8] <- 1.0
        X_tr <- sweep(sweep(X_tr_raw, 2L, mu_sc, "-"), 2L, sd_sc, "/")
        X_te <- sweep(sweep(X_te_raw, 2L, mu_sc, "-"), 2L, sd_sc, "/")
        w_tr <- .balance_cda_class_weights(as.character(y_tr), w_a_pos[tr], g_levels)
        mu_f <- matrix(0.0, nrow = G, ncol = p_f); W_f <- matrix(0.0, nrow = p_f, ncol = p_f)
        Xc_f <- matrix(0.0, nrow = nrow(X_tr), ncol = p_f); w_corr <- 0.0; pres_k <- logical(G)
        for (k in seq_len(G)) {
          ik <- which(as.integer(y_tr) == k); if (length(ik) == 0L) next
          pres_k[k] <- TRUE; wk <- w_tr[ik]; sw <- sum(wk); w_corr <- w_corr + (sum(wk^2) / sw)
          mk <- colSums(X_tr[ik, , drop = FALSE] * wk) / sw; mu_f[k, ] <- mk
          dk <- sweep(X_tr[ik, , drop = FALSE], 2L, mk, "-"); Xc_f[ik, ] <- dk
          W_f <- W_f + crossprod(dk, dk * wk)
        }
        pk_idx <- which(pres_k); S_wf <- W_f / max(sum(w_tr) - w_corr, 1.0)
        S_rf <- compute_ledoit_wolf_cov(S_wf, X_centered = Xc_f, n_obs = nrow(X_tr), weights = w_tr)
        if (is.list(S_rf) && !is.null(S_rf$S_reg)) S_rf <- S_rf$S_reg
        S_if <- tryCatch(solve(S_rf), error = function(e) diag(1.0 / pmax(diag(S_rf), 1e-5), nrow = p_f, ncol = p_f))
        pm_f <- matrix(0.0, nrow = length(te), ncol = G); dm_f <- matrix(NA_real_, nrow = length(te), ncol = G)
        for (ti in seq_along(te)) {
          if (length(pk_idx) == 0L) { pm_f[ti, ] <- 1.0 / G; next }
          diff_i <- sweep(mu_f[pk_idx, , drop = FALSE], 2L, X_te[ti, ], "-")
          d2_p <- pmax(0.0, rowSums((diff_i %*% S_if) * diff_i)); dm_f[ti, pk_idx] <- d2_p
          ll_p <- log(priors[pk_idx]) - 0.5 * d2_p; pp_p <- exp(ll_p - max(ll_p))
          pm_f[ti, pk_idx] <- pp_p / max(sum(pp_p), 1e-12)
        }
        b_cnt <- b_cnt + 1L; idx_o <- c(idx_o, te); p_list[[b_cnt]] <- pm_f; d_list[[b_cnt]] <- dm_f
      }
      list(idx = idx_o, P = if (b_cnt > 0L) do.call(rbind, p_list) else NULL, D = if (b_cnt > 0L) do.call(rbind, d_list) else NULL)
    }
    n_wo <- if (length(u_folds) >= 2L && N_a >= 60L && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(64L, length(u_folds)) else 1L
    if (n_wo > 1L && exists("plantmatics_par_lapply", mode = "function")) {
      o_ch <- parallel::splitIndices(length(u_folds), min(length(u_folds), n_wo))
      o_res <- plantmatics_par_lapply(o_ch, function(ci) oof_chunk_fn(u_folds[ci]), mc.cores = length(o_ch), mc.preschedule = FALSE)
      for (or in o_res) if (length(or$idx) > 0L) { P_oof_act[or$idx, ] <- or$P; D2_oof_act[or$idx, ] <- or$D }
    } else {
      or1 <- oof_chunk_fn(u_folds)
      if (length(or1$idx) > 0L) { P_oof_act[or1$idx, ] <- or1$P; D2_oof_act[or1$idx, ] <- or1$D }
    }

    for (k in seq_len(G)) {
      ik <- which(as.integer(y_fac) == k)
      cl_map[k] <- if (length(ik) > 0L) round(max(0.52, min(0.86, sum(w_a_pos[ik] * P_oof_act[ik, k]) / sum(w_a_pos[ik]))), 4) else 0.68
    }
    pred_chr <- as.character(predicted_taxon_all)
    for (pos_a in seq_len(N_a)) { ri <- active_idx[pos_a]; pr_tx <- pred_chr[ri]; if (!is.na(pr_tx) && (pr_tx %in% g_levels)) oof_prob[ri] <- round(P_oof_act[pos_a, pr_tx], 4) }
    hit_pr <- match(pred_chr, g_levels); ok_pr <- which(!is.na(hit_pr))
    if (length(ok_pr) > 0L) cl_thr_vec[ok_pr] <- cl_map[hit_pr[ok_pr]]

    # 3. Sympatric Gold-Baseline Bayes Factor & Target-Congener Observed-Subset Ellipsoid Audit
    plaus_mat <- .build_step04_sympatric_matrix(coords_df, active_idx, y_a, g_levels)
    D2_full_all <- if (!is.null(D2_obs_pre) && identical(dim(D2_obs_pre), c(n_all, G))) D2_obs_pre else matrix(0.0, nrow = n_all, ncol = G, dimnames = list(NULL, g_levels))
    D2_can_all <- matrix(0.0, nrow = n_all, ncol = G, dimnames = list(NULL, g_levels))
    has_can <- !is.null(Z_all_full) && !is.null(centroids_full) && nrow(Z_all_full) == n_all && nrow(centroids_full) == G
    for (k in seq_len(G)) {
      if (is.null(D2_obs_pre)) {
        dx_k <- sweep(X_proj, 2L, group_means[k, ], "-")
        D2_full_all[, k] <- pmax(0.0, rowSums((dx_k %*% S_inv) * dx_k)) / (1.0 + 1.0 / max(1.0, neff_g[k]))
      }
      if (has_can) {
        dz_k <- sweep(Z_all_full, 2L, centroids_full[k, ], "-")
        D2_can_all[, k] <- pmax(0.0, rowSums(dz_k^2))
      } else {
        D2_can_all[, k] <- D2_full_all[, k]
      }
    }
    for (i in seq_len(n_all)) {
      gi <- grp_chr[i]
      if (is.na(gi) || !(gi %in% g_levels)) next
      ki <- match(gi, g_levels)
      ap <- act_pos_map[i]
      if (!is.na(ap)) {
        given_prob[i] <- P_oof_act[ap, ki]
        d2_vec <- D2_oof_act[ap, ]
        if (any(!is.finite(d2_vec))) d2_vec <- D2_can_all[i, ]
      } else {
        given_prob[i] <- if (!is.null(post_probs) && nrow(post_probs) == n_all) post_probs[i, ki] else NA_real_
        d2_vec <- D2_can_all[i, ]
      }
      oth <- setdiff(seq_len(G), ki)
      if (!is.null(plaus_mat)) {
        sym_oth <- oth[plaus_mat[i, oth]]
        if (length(sym_oth) > 0L) oth <- sym_oth else oth <- integer(0)
      }
      if (length(oth) == 0L) next
      best_o <- oth[order(d2_vec[oth], D2_full_all[i, oth])[1L]]
      sym_best_tx[i] <- g_levels[best_o]
      sym_gold_d2[i] <- round(if (!is.na(ap) && is.finite(D2_oof_act[ap, best_o])) D2_oof_act[ap, best_o] / (1.0 + 1.0 / max(1.0, neff_g[best_o])) else D2_full_all[i, best_o], 4)
      sym_can_d2[i] <- round(d2_vec[best_o], 4)
      log_bf <- 0.5 * (d2_vec[ki] - d2_vec[best_o])
      bf_val <- exp(max(-12.0, min(9.21034, log_bf)))
      sym_bf_vec[i] <- round(bf_val, 3)
      sym_post_p[i] <- round(bf_val / (1.0 + bf_val), 4)
    }
    P_oof_full[active_idx, ] <- P_oof_act
    D2_gold_mat <- D2_full_all
    if (is.null(D2_obs_pre)) {
      for (pos_a in seq_len(N_a)) {
        ri <- active_idx[pos_a]; ok_d <- is.finite(D2_oof_act[pos_a, ])
        if (any(ok_d)) D2_gold_mat[ri, ok_d] <- D2_oof_act[pos_a, ok_d] / (1.0 + 1.0 / pmax(1.0, neff_g[ok_d]))
      }
    } else {
      for (pos_a in seq_len(N_a)) {
        ri <- active_idx[pos_a]; ki_r <- match(grp_chr[ri], g_levels)
        if (!is.na(ki_r) && is.finite(self_d2[ri])) D2_gold_mat[ri, ki_r] <- self_d2[ri]
      }
    }
    D2_can_mat <- D2_can_all
    for (pos_a in seq_len(N_a)) {
      ri <- active_idx[pos_a]; ok_d <- is.finite(D2_oof_act[pos_a, ])
      if (any(ok_d)) D2_can_mat[ri, ok_d] <- D2_oof_act[pos_a, ok_d]
    }
  }

  list(self_morph_mahal_d2 = self_d2, self_morph_df = self_df, self_morph_neff = self_neff, neff_g = neff_g, oof_post_probs = P_oof_full, oof_posterior_prob = round(oof_prob, 4),
       oof_fold_id = oof_fold_all, cl_target_threshold = cl_thr_vec, cl_class_map = cl_map, given_taxon_prob = round(given_prob, 4), sympatric_best_taxon = sym_best_tx,
       sympatric_posterior_prob = sym_post_p, sympatric_bf_vs_given = sym_bf_vec, target_congener_gold_d2 = sym_gold_d2,
       target_congener_can_d2 = sym_can_d2, D2_gold_mat = D2_gold_mat, D2_can_mat = D2_can_mat)
}

.recompute_unified_oof_audit_metrics <- function(df, cda_res, P_ens, P_oof_ens = NULL, P_pf = NULL) {
  if (is.null(P_ens) || !is.matrix(P_ens) || ncol(P_ens) < 2L || nrow(P_ens) != nrow(df)) return(cda_res)
  g_levels <- colnames(P_ens); G <- length(g_levels); n_all <- nrow(P_ens)
  act_idx <- which(as.logical(cda_res$is_active))
  P_cal <- if (!is.null(P_oof_ens) && is.matrix(P_oof_ens) && identical(dim(P_oof_ens), dim(P_ens))) P_oof_ens else {
    pm <- matrix(NA_real_, nrow = n_all, ncol = G, dimnames = dimnames(P_ens)); pm[act_idx, ] <- P_ens[act_idx, , drop = FALSE]; pm
  }
  grp_chr <- if (!is.null(cda_res$grouping_col)) as.character(cda_res$grouping_col) else as.character(df$species_standardized)
  w_act <- if (!is.null(cda_res$authority_weight)) as.numeric(cda_res$authority_weight[act_idx]) else rep(1.0, length(act_idx))
  w_act[!is.finite(w_act) | w_act <= 0] <- 1.0
  cl_map <- stats::setNames(rep(0.68, G), g_levels)
  for (k in seq_len(G)) {
    ik <- which(grp_chr[act_idx] == g_levels[k] & is.finite(P_cal[act_idx, k]))
    if (length(ik) > 0L) {
      wk <- w_act[ik]; tk_raw <- sum(wk * P_cal[act_idx[ik], k]) / sum(wk)
      cl_map[k] <- round(max(0.52, min(0.86, tk_raw)), 4)
    }
  }
  top1 <- max.col(P_ens, ties.method = "first")
  cda_res$oof_post_probs <- P_cal; oof_top_v <- rep(NA_real_, n_all)
  if (length(act_idx) > 0L) oof_top_v[act_idx] <- round(P_cal[cbind(act_idx, top1[act_idx])], 4)
  cda_res$oof_posterior_prob <- oof_top_v; cda_res$cl_class_map <- cl_map; cda_res$cl_target_threshold <- unname(cl_map[top1])
  plaus_mat <- .build_step04_sympatric_matrix(df, act_idx, grp_chr[act_idx], g_levels)
  given_p <- rep(NA_real_, n_all)
  ki_v <- match(grp_chr, g_levels); ok_k <- which(!is.na(ki_v))
  if (length(ok_k) > 0L) given_p[ok_k] <- round(P_ens[cbind(ok_k, ki_v[ok_k])], 4)
  cda_res$given_taxon_prob <- given_p
  if (exists("compute_congener_core_capture_and_pf_bf_r", mode = "function")) {
    return(compute_congener_core_capture_and_pf_bf_r(df, cda_res, P_pf = if (!is.null(P_pf)) P_pf else P_ens, plaus_mat = plaus_mat))
  }
  cda_res
}

.format_step04_anchor_audit_reason <- function(i, df, cda_res, raw_sp, pred_sp, post_p, is_act) {
  if (is.na(pred_sp) || !nzchar(pred_sp) || !is.finite(post_p)) {
    return(list(flag = FALSE, triage = "LOW", reason = "Topology_Only_Unprojected_Multi_Island"))
  }
  ats <- if (!is.null(cda_res$anchor_tier_source) && length(cda_res$anchor_tier_source) >= i) as.character(cda_res$anchor_tier_source[i]) else ""
  det_t <- if ("determiner_tier" %in% names(df)) as.character(df$determiner_tier[i]) else ""
  mts <- if ("morph_tier_source" %in% names(df)) as.character(df$morph_tier_source[i]) else "Basal_Rosette"
  is_typ <- (!is.na(ats) && ats == "Tier_0_Type_Anchor") || ("is_type_specimen" %in% names(df) && isTRUE(as.logical(df$is_type_specimen[i])))
  is_promo <- (!is.na(ats) && ats == "Tier_3_Bronze_Promoted") || (!is.null(cda_res$is_promoted_bronze) && isTRUE(as.logical(cda_res$is_promoted_bronze[i])))

  is_morphotype_grp <- grepl("^Morphotype_K", raw_sp) || grepl("^Morphotype_K", pred_sp)
  if (isTRUE(cda_res$is_intraspecific_mode) && grepl("^Morphotype_K[0-9]+$", pred_sp) && !grepl("^Morphotype_K[0-9]+$", raw_sp)) {
    return(list(flag = FALSE, triage = "CLEAN", reason = sprintf("Projected_Intraspecific_%s", pred_sp)))
  }
  self_d2_i <- if (!is.null(cda_res$self_morph_mahal_d2) && length(cda_res$self_morph_mahal_d2) >= i) cda_res$self_morph_mahal_d2[i] else NA_real_
  self_df_i <- if (!is.null(cda_res$self_morph_df) && length(cda_res$self_morph_df) >= i && !is.na(cda_res$self_morph_df[i])) as.integer(cda_res$self_morph_df[i]) else 3L
  neff_i <- if (!is.null(cda_res$self_morph_neff) && length(cda_res$self_morph_neff) >= i && is.finite(cda_res$self_morph_neff[i])) as.numeric(cda_res$self_morph_neff[i]) else as.numeric(max(self_df_i + 3L, sum(cda_res$is_active, na.rm = TRUE)))
  chew_cut <- function(p_v, ne_v, div_pred = TRUE) {
    ne_u <- if (is.finite(ne_v) && ne_v > (p_v + 2.0)) ne_v else (p_v + 2.0)
    raw_c <- if (exists(".chew_hotelling_pred_d2_cutoff_r", mode = "function")) .chew_hotelling_pred_d2_cutoff_r(0.95, p_v, ne_u) else ((ne_u + 1.0) * (ne_u - 1.0) * p_v / (ne_u * max(1.0, ne_u - p_v))) * stats::qf(0.95, df1 = p_v, df2 = max(1.0, ne_u - p_v))
    if (isTRUE(div_pred)) raw_c / ((ne_u + 1.0) / ne_u) else raw_c
  }
  in_self_95 <- !is_morphotype_grp && is.finite(self_d2_i) && (self_d2_i <= chew_cut(max(1L, self_df_i), neff_i, TRUE))
  oof_p_i <- if (!is.null(cda_res$oof_posterior_prob) && length(cda_res$oof_posterior_prob) >= i && is.finite(cda_res$oof_posterior_prob[i])) cda_res$oof_posterior_prob[i] else post_p
  cl_thr_i <- if (!is.null(cda_res$cl_target_threshold) && length(cda_res$cl_target_threshold) >= i && is.finite(cda_res$cl_target_threshold[i])) cda_res$cl_target_threshold[i] else NA_real_
  sym_sp_i <- if (!is.null(cda_res$sympatric_best_taxon) && length(cda_res$sympatric_best_taxon) >= i) as.character(cda_res$sympatric_best_taxon[i]) else NA_character_
  sym_bf_i <- if (!is.null(cda_res$sympatric_bf_vs_given) && length(cda_res$sympatric_bf_vs_given) >= i) cda_res$sympatric_bf_vs_given[i] else NA_real_
  sym_pp_i <- if (!is.null(cda_res$sympatric_posterior_prob) && length(cda_res$sympatric_posterior_prob) >= i) cda_res$sympatric_posterior_prob[i] else NA_real_
  sym_d2_i <- if (!is.null(cda_res$target_congener_gold_d2) && length(cda_res$target_congener_gold_d2) >= i) cda_res$target_congener_gold_d2[i] else NA_real_
  sym_cd2_i <- if (!is.null(cda_res$target_congener_can_d2) && length(cda_res$target_congener_can_d2) >= i) cda_res$target_congener_can_d2[i] else NA_real_
  k_can_i <- max(1L, if (!is.null(cda_res$num_canonical_axes) && is.finite(cda_res$num_canonical_axes)) as.integer(cda_res$num_canonical_axes) else 3L)
  sym_ne_i <- if (!is.null(cda_res$neff_g) && !is.na(sym_sp_i) && (sym_sp_i %in% names(cda_res$neff_g))) as.numeric(cda_res$neff_g[[sym_sp_i]]) else neff_i
  in_sym_gold_95 <- !is_typ && !is_morphotype_grp && !is.na(sym_sp_i) && nzchar(sym_sp_i) && (sym_sp_i != raw_sp) &&
    is.finite(sym_d2_i) && (sym_d2_i <= chew_cut(max(1L, self_df_i), sym_ne_i, TRUE)) &&
    (!is.finite(sym_cd2_i) || sym_cd2_i <= chew_cut(k_can_i, sym_ne_i, FALSE))
  bf_cut_i <- if (is_act || (!is.na(det_t) && det_t == "Tier_1_Gold")) 40.0 else if (!is.na(det_t) && (det_t %in% c("Tier_2_Silver", "Tier_1b_Author_Hypothesis"))) 25.0 else 15.0
  pass_sym_bf <- in_sym_gold_95 && is.finite(sym_bf_i) && (sym_bf_i >= bf_cut_i) && is.finite(sym_pp_i) && (sym_pp_i >= 0.80)

  if (is_act) {
    act_lbl <- if (is_typ) "Type_Anchor" else if (is_promo) "Promoted_Bronze_Anchor" else if (!is.na(det_t) && det_t == "Tier_2_Silver") "Tier2_Silver_Anchor" else "Tier1_Gold_Anchor"
    disc_pref <- if (is_typ) "Type_Anchor" else if (is_promo) "Promoted_Bronze" else if (!is.na(det_t) && det_t == "Tier_2_Silver") "Tier_2_Silver" else "Tier_1_Gold"
    if (pass_sym_bf && !in_self_95) return(list(flag = TRUE, triage = "HIGH", reason = sprintf("%s_Gold_BF_Discordance_to_%s", disc_pref, gsub(" ", "_", sym_sp_i))))
    if (raw_sp == pred_sp) return(list(flag = FALSE, triage = "CLEAN", reason = paste0("Verified_", act_lbl)))
    if (in_self_95) return(list(flag = FALSE, triage = "LOW", reason = paste0(disc_pref, "_Within_Self_Ellipsoid")))
    act_cut <- if (is.finite(cl_thr_i)) max(0.80, cl_thr_i) else 0.85
    if (oof_p_i >= act_cut && post_p >= 0.80) return(list(flag = TRUE, triage = "HIGH", reason = sprintf("%s_Morphological_Discordance_to_%s", disc_pref, gsub(" ", "_", pred_sp))))
    return(list(flag = FALSE, triage = "MEDIUM", reason = paste0(disc_pref, "_Borderline_Variant")))
  }
  cong_lbl <- if (!is.na(mts) && mts == "Cauline_Only_Fallback") {
    "Congruent_Cauline_Fallback_Determination"
  } else if (!is.na(det_t) && det_t %in% c("Tier_0_Type_Anchor", "Tier_1_Gold", "Tier_2_Silver")) {
    "Congruent_Passive_Specialist_Determination"
  } else {
    "Congruent_Bronze_Determination"
  }
  if (raw_sp == pred_sp && post_p >= 0.75 && !pass_sym_bf) return(list(flag = FALSE, triage = "CLEAN", reason = cong_lbl))
  pas_cut <- if (is.finite(cl_thr_i)) max(0.65, min(0.78, cl_thr_i)) else 0.70
  if (raw_sp != pred_sp && !in_self_95 && post_p >= pas_cut) {
    return(list(flag = TRUE, triage = "HIGH", reason = sprintf("%s_Discordant_to_%s", gsub(" ", "_", raw_sp), gsub(" ", "_", pred_sp))))
  }
  if (pass_sym_bf) return(list(flag = TRUE, triage = "HIGH", reason = sprintf("%s_Gold_BF_Discordant_to_%s", gsub(" ", "_", raw_sp), gsub(" ", "_", sym_sp_i))))
  if (raw_sp != pred_sp && in_self_95) return(list(flag = FALSE, triage = "LOW", reason = "Within_Self_Ellipsoid_Overlap_Protected"))
  if (post_p < 0.60) return(list(flag = FALSE, triage = "MEDIUM", reason = "Morphological_Intermediate_Ambiguous"))
  if (raw_sp != pred_sp) return(list(flag = TRUE, triage = "MEDIUM", reason = "Candidate_Discordance_Moderate_Posterior"))
  list(flag = FALSE, triage = "LOW", reason = "Minor_Uncertainty")
}
