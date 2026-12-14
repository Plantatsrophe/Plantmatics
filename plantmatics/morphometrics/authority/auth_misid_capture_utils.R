if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/morphometrics/authority/auth_misid_capture_utils.R
# Observed-subset LODO Chew-Hotelling distances, multi-organ block concordance,
# prior-free sympatric Bayes factors, congener core capture, and native-voucher
# Stage 3 GMM cluster floor enforcement. Pure POSIX ERE compliant.
# ==============================================================================

.chew_hotelling_d2_cut_r <- function(q = 0.95, p_dim = 3L, n_eff = 30.0, div_pred = TRUE) {
  p_v <- max(1.0, as.numeric(p_dim))
  ne_u <- if (is.finite(n_eff) && as.numeric(n_eff) > (p_v + 2.0)) as.numeric(n_eff) else (p_v + 2.0)
  raw_c <- if (exists(".chew_hotelling_pred_d2_cutoff_r", mode = "function")) {
    .chew_hotelling_pred_d2_cutoff_r(as.numeric(q), p_v, ne_u)
  } else {
    nu_d <- max(1.0, ne_u - p_v)
    ((ne_u + 1.0) * (ne_u - 1.0) * p_v / (ne_u * nu_d)) * stats::qf(as.numeric(q), df1 = p_v, df2 = nu_d)
  }
  if (isTRUE(div_pred)) raw_c / ((ne_u + 1.0) / ne_u) else raw_c
}

compute_observed_subset_lodo_d2_r <- function(
  X_proj, X_raw_obs, active_idx, y_a, w_a, g_levels, group_means, S_reg,
  grouping_col_all, deme_vec, neff_g
) {
  n_all <- nrow(X_proj); p <- max(1L, ncol(X_proj)); G <- length(g_levels); N_a <- length(active_idx)
  self_d2 <- rep(NA_real_, n_all); self_df <- rep(as.integer(p), n_all); self_neff <- rep(NA_real_, n_all)
  D2_obs_mat <- matrix(NA_real_, nrow = n_all, ncol = G, dimnames = list(NULL, g_levels))
  if (n_all == 0L || G == 0L) {
    return(list(self_d2 = self_d2, self_df = self_df, self_neff = self_neff, D2_obs_mat = D2_obs_mat))
  }
  has_raw <- !is.null(X_raw_obs) && is.matrix(X_raw_obs) && nrow(X_raw_obs) == n_all && ncol(X_raw_obs) == p
  obs_mat <- if (has_raw) (is.finite(X_raw_obs) & is.finite(X_proj)) else is.finite(X_proj)
  zero_r <- which(rowSums(obs_mat) == 0L)
  if (length(zero_r) > 0L) obs_mat[zero_r, ] <- is.finite(X_proj[zero_r, , drop = FALSE])

  pat_keys <- apply(obs_mat, 1L, function(r) {
    idx_o <- which(r)
    if (length(idx_o) == 0L) "" else paste(idx_o, collapse = ",")
  })
  u_pats <- sort(unique(pat_keys[nzchar(pat_keys)]))

  sum_w_g <- stats::setNames(numeric(G), g_levels)
  sum_wx_g <- matrix(0.0, nrow = G, ncol = p, dimnames = list(g_levels, colnames(X_proj)))
  n_act_g <- stats::setNames(integer(G), g_levels)
  act_pos_map <- rep(NA_integer_, n_all)
  if (N_a > 0L) act_pos_map[active_idx] <- seq_len(N_a)
  w_a_pos <- if (N_a > 0L) pmax(1e-6, as.numeric(w_a)) else numeric(0)
  idx_by_k <- vector("list", G)
  for (k in seq_len(G)) {
    mk <- which(y_a == g_levels[k]); idx_by_k[[k]] <- mk; n_act_g[k] <- length(mk)
    if (length(mk) > 0L) {
      wk <- w_a_pos[mk]; sum_w_g[k] <- sum(wk)
      sum_wx_g[k, ] <- colSums(X_proj[active_idx[mk], , drop = FALSE] * wk)
    } else {
      sum_wx_g[k, ] <- group_means[k, ]; sum_w_g[k] <- 1.0
    }
  }
  ki_all <- match(as.character(grouping_col_all), g_levels)

  eval_pat <- function(pk) {
    rows_p <- which(pat_keys == pk)
    obs_idx <- as.integer(strsplit(pk, ",", fixed = TRUE)[[1L]])
    p_sub <- length(obs_idx); m_r <- length(rows_p)
    S_sub <- S_reg[obs_idx, obs_idx, drop = FALSE]
    S_inv_p <- tryCatch(solve(S_sub), error = function(e) diag(1.0 / pmax(diag(S_sub), 1e-5), nrow = p_sub, ncol = p_sub))
    Xp_sub <- X_proj[rows_p, obs_idx, drop = FALSE]
    d2_m <- matrix(0.0, nrow = m_r, ncol = G)
    for (k in seq_len(G)) {
      dk <- sweep(Xp_sub, 2L, group_means[k, obs_idx], "-")
      d2_m[, k] <- pmax(0.0, rowSums((dk %*% S_inv_p) * dk)) / (1.0 + 1.0 / max(1.0, as.numeric(neff_g[k])))
    }
    sd2_p <- rep(NA_real_, m_r); sne_p <- rep(NA_real_, m_r)
    ki_p <- ki_all[rows_p]; ap_p <- act_pos_map[rows_p]
    ok_loc <- which(!is.na(ki_p))
    if (length(ok_loc) > 0L) {
      mu_loc <- group_means[ki_p[ok_loc], obs_idx, drop = FALSE]
      ne_loc <- as.numeric(neff_g[ki_p[ok_loc]])
      for (jj in which(!is.na(ap_p[ok_loc]) & (n_act_g[ki_p[ok_loc]] >= 3L))) {
        ki <- ki_p[ok_loc[jj]]; ap <- ap_p[ok_loc[jj]]; mk <- idx_by_k[[ki]]
        same_dm <- mk[deme_vec[mk] == deme_vec[ap]]; rem_mk <- setdiff(mk, same_dm)
        if (length(rem_mk) >= 2L && sum(w_a_pos[rem_mk]) > 1e-8) {
          wr <- w_a_pos[rem_mk]
          mu_loc[jj, ] <- colSums(X_proj[active_idx[rem_mk], obs_idx, drop = FALSE] * wr) / sum(wr)
          ne_loc[jj] <- max(1.0, (sum(wr)^2) / max(sum(wr^2), 1e-12))
        } else {
          rw_l <- as.numeric(sum_w_g[ki]) - w_a_pos[ap]
          if (rw_l > 1e-8) mu_loc[jj, ] <- (sum_wx_g[ki, obs_idx] - Xp_sub[ok_loc[jj], ] * w_a_pos[ap]) / rw_l
          ne_loc[jj] <- max(1.0, ne_loc[jj] - 1.0)
        }
      }
      dv_loc <- Xp_sub[ok_loc, , drop = FALSE] - mu_loc
      raw_loc <- pmax(0.0, rowSums((dv_loc %*% S_inv_p) * dv_loc))
      sd2_p[ok_loc] <- round(raw_loc / (1.0 + 1.0 / pmax(1.0, ne_loc)), 4)
      sne_p[ok_loc] <- round(ne_loc, 3)
    }
    list(rows = rows_p, p_sub = as.integer(p_sub), self_d2 = sd2_p, self_neff = sne_p, d2_mat = d2_m)
  }

  n_wp <- if (length(u_pats) >= 2L && n_all >= 60L && exists("resolve_plantmatics_workers", mode = "function")) {
    resolve_plantmatics_workers(64L, length(u_pats))
  } else 1L
  pat_res <- if (n_wp > 1L && exists("plantmatics_par_lapply", mode = "function")) {
    plantmatics_par_lapply(u_pats, eval_pat, mc.cores = n_wp, mc.preschedule = FALSE)
  } else {
    lapply(u_pats, eval_pat)
  }
  for (pr in pat_res) {
    rr <- pr$rows
    self_d2[rr] <- pr$self_d2; self_df[rr] <- pr$p_sub; self_neff[rr] <- pr$self_neff
    D2_obs_mat[rr, ] <- pr$d2_mat
  }
  list(self_d2 = self_d2, self_df = self_df, self_neff = self_neff, D2_obs_mat = D2_obs_mat)
}

.get_step04_organ_block_cols_r <- function(df_names) {
  pick_one <- function(bases) {
    out <- character(0)
    for (b in bases) {
      if (b %in% df_names) out <- c(out, b)
      else if (paste0(b, "_std") %in% df_names) out <- c(out, paste0(b, "_std"))
    }
    unique(out)
  }
  pcs <- grep("^PC[0-9]+$", df_names, value = TRUE)
  ects <- pick_one(c(paste0("ECT_PC", seq_len(8L)), "ect_lobe_complexity", "rosette_ECT1_iqr"))
  list(
    outline_efa_ect = unique(c(pcs, ects)),
    basal_blade_petiole = pick_one(c(
      "solidity", "q25_solidity", "dissection_index", "basal_cordate_index", "bas_bci_max",
      "terminal_lobe_area_frac", "margin_serration_index", "margin_tooth_acuteness",
      "base_angle_deg", "apex_angle_deg", "lamina_curvature", "aspect_ratio",
      "petiole_to_blade_ratio", "sinus_indentation_ratio", "lateral_lobe_count",
      "tooth_freq_per_cm", "abs_C1_med", "abs_B2_med", "within_rosette_efa_dispersion",
      "bas_blade_wid_q75", "bas_blade_wid_iqr"
    )),
    cauline_ontogeny = pick_one(c(
      "Cauline_PC1", "Cauline_PC2", "Cauline_ECT_PC1", "cauline_solidity_med",
      "cauline_dissection_index_med", "cauline_ect_lobe_complexity", "auriculate_clasping_score",
      "basal_vs_cauline_solidity_delta", "heteroblasty_efa_distance", "heteroblasty_ect_distance",
      "ontogeny_efa_slope_pc1", "ontogeny_ect_slope_pc1", "ontogeny_solidity_slope",
      "ontogeny_ar_slope", "ontogeny_mid_curvature"
    )),
    calibrated_stature = pick_one(c(
      "log_centsize_mm", "log_blade_length_mm", "log_blade_width_mm", "log_total_basal_leaf_length_mm",
      "log_rosette_span_mm", "log_petiole_length_mm", "log_petiole_width_mm", "log_plant_height_cm",
      "scape_to_basal_leaf_ratio", "root_spread_ar", "stolon_bridge_score", "root_crown_width_mm",
      "root_branching_density"
    )),
    capitulum_corymb = pick_one(c(
      "log1p_capitulum_count", "involucre_height_mm", "corymb_span_mm",
      "corymb_flatness_ratio", "corymb_peduncle_spacing_mm"
    )),
    vestiture_melanism = pick_one(c(
      "phyllary_tip_melanism_l", "phyllary_tip_melanism_a",
      "coral_vestiture_score", "vest_white_wool_frac", "vest_wool_whiteness_idx",
      "vest_glcm_dissim", "vest_glcm_contrast", "vest_lbp3_entropy",
      "blade_cie_l_q85_sheet_delta", "basal_zone_cie_l_delta",
      "axil_wool_gabor_aniso", "axil_wool_glcm_contrast"
    ))
  )
}

compute_organ_block_concordance_r <- function(df, active_idx, y_a, w_a, g_levels, grp_chr, target_tx_vec) {
  n_all <- if (is.data.frame(df)) nrow(df) else 0L
  G <- length(g_levels)
  if (n_all == 0L || G < 2L || length(active_idx) < 4L) {
    return(list(
      n_observed_organ_blocks = rep(0L, n_all),
      n_concordant_organ_blocks = rep(0L, n_all),
      retains_given_non_foliar = rep(FALSE, n_all)
    ))
  }
  blk_defs <- .get_step04_organ_block_cols_r(names(df))
  blk_names <- names(blk_defs)
  non_foliar_blks <- c("cauline_ontogeny", "calibrated_stature", "capitulum_corymb", "vestiture_melanism")
  ki_all <- match(as.character(grp_chr), g_levels)
  ti_all <- match(as.character(target_tx_vec), g_levels)
  w_a_pos <- pmax(1e-6, as.numeric(w_a))

  eval_block <- function(bnm) {
    bcols <- blk_defs[[bnm]]
    obs_b <- rep(FALSE, n_all); fav_b <- rep(FALSE, n_all); ret_g <- rep(FALSE, n_all)
    if (length(bcols) == 0L) return(list(obs = obs_b, fav = fav_b, ret_g = ret_g, is_nf = bnm %in% non_foliar_blks))
    Xb <- matrix(NA_real_, nrow = n_all, ncol = length(bcols))
    for (j in seq_along(bcols)) Xb[, j] <- suppressWarnings(as.numeric(df[[bcols[j]]]))
    Xb_act <- Xb[active_idx, , drop = FALSE]
    mu_a <- apply(Xb_act, 2L, function(v) { vf <- v[is.finite(v)]; if (length(vf) >= 2L) mean(vf) else NA_real_ })
    sd_a <- apply(Xb_act, 2L, function(v) { vf <- v[is.finite(v)]; if (length(vf) >= 3L) stats::sd(vf) else NA_real_ })
    keep_j <- which(is.finite(mu_a) & is.finite(sd_a) & sd_a > 1e-6)
    if (length(keep_j) == 0L) return(list(obs = obs_b, fav = fav_b, ret_g = ret_g, is_nf = bnm %in% non_foliar_blks))
    Zb <- sweep(sweep(Xb[, keep_j, drop = FALSE], 2L, mu_a[keep_j], "-"), 2L, sd_a[keep_j], "/")
    p_b <- ncol(Zb)
    mu_k <- matrix(NA_real_, nrow = G, ncol = p_b)
    for (k in seq_len(G)) {
      mk <- which(y_a == g_levels[k])
      if (length(mk) < 2L) next
      zk <- Zb[active_idx[mk], , drop = FALSE]; wk <- w_a_pos[mk]
      for (j in seq_len(p_b)) {
        ok_j <- is.finite(zk[, j])
        if (sum(ok_j) >= 2L) mu_k[k, j] <- sum(zk[ok_j, j] * wk[ok_j]) / sum(wk[ok_j])
      }
    }
    if (sum(rowSums(is.finite(mu_k)) >= 1L) < 2L) return(list(obs = obs_b, fav = fav_b, ret_g = ret_g, is_nf = bnm %in% non_foliar_blks))
    obs_b <- rowSums(is.finite(Zb)) >= 1L
    is_nf <- bnm %in% non_foliar_blks
    for (i in which(obs_b)) {
      ki <- ki_all[i]; ti <- ti_all[i]
      if (is.na(ki)) next
      if (!is.na(ti) && ti != ki) {
        sh <- which(is.finite(Zb[i, ]) & is.finite(mu_k[ki, ]) & is.finite(mu_k[ti, ]))
        if (length(sh) >= 1L) {
          diff_gt <- abs(mu_k[ti, sh] - mu_k[ki, sh])
          diag_sh <- sh[is.finite(diff_gt) & (diff_gt >= 0.35)]
          sh_u <- if (length(diag_sh) >= 1L) diag_sh else sh
          w_sh <- if (length(diag_sh) >= 1L) pmin(diff_gt[match(sh_u, sh)]^2, 4.0) else rep(1.0, length(sh_u))
          w_sh <- w_sh / max(sum(w_sh), 1e-12)
          msd_g <- sum(w_sh * ((Zb[i, sh_u] - mu_k[ki, sh_u])^2))
          msd_t <- sum(w_sh * ((Zb[i, sh_u] - mu_k[ti, sh_u])^2))
          if (is.finite(msd_g) && is.finite(msd_t) && ((msd_g - msd_t) > 0.25) && (msd_t < 0.85 * msd_g)) fav_b[i] <- TRUE
          if (is_nf && is.finite(msd_g) && is.finite(msd_t) && (msd_g <= 2.0) && ((msd_t - msd_g) > 0.25) && (msd_g < 0.85 * msd_t)) ret_g[i] <- TRUE
        }
      } else if (is_nf) {
        sh_g <- which(is.finite(Zb[i, ]) & is.finite(mu_k[ki, ]))
        if (length(sh_g) >= 1L && mean((Zb[i, sh_g] - mu_k[ki, sh_g])^2) <= 2.25) ret_g[i] <- TRUE
      }
    }
    list(obs = obs_b, fav = fav_b, ret_g = ret_g, is_nf = is_nf)
  }

  n_wb <- if (n_all >= 120L && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(64L, length(blk_names)) else 1L
  b_res <- if (n_wb > 1L && exists("plantmatics_par_lapply", mode = "function")) {
    plantmatics_par_lapply(blk_names, eval_block, mc.cores = n_wb, mc.preschedule = FALSE)
  } else {
    lapply(blk_names, eval_block)
  }
  n_obs <- integer(n_all); n_fav <- integer(n_all); any_nf_ret <- rep(FALSE, n_all); any_nf_fav <- rep(FALSE, n_all)
  for (br in b_res) {
    n_obs <- n_obs + as.integer(br$obs)
    n_fav <- n_fav + as.integer(br$fav)
    if (isTRUE(br$is_nf)) { any_nf_ret <- any_nf_ret | br$ret_g; any_nf_fav <- any_nf_fav | br$fav }
  }
  ret_nf <- any_nf_ret & !any_nf_fav
  list(n_observed_organ_blocks = n_obs, n_concordant_organ_blocks = n_fav, retains_given_non_foliar = ret_nf)
}

compute_congener_core_capture_and_pf_bf_r <- function(df, cda_res, P_pf = NULL, plaus_mat = NULL) {
  n_all <- if (is.data.frame(df)) nrow(df) else 0L
  if (n_all == 0L || is.null(cda_res)) return(cda_res)
  P_ref <- if (!is.null(P_pf) && is.matrix(P_pf) && nrow(P_pf) == n_all && ncol(P_pf) >= 2L) P_pf else if (!is.null(cda_res$P_pf_all) && is.matrix(cda_res$P_pf_all) && nrow(cda_res$P_pf_all) == n_all) cda_res$P_pf_all else NULL
  if (is.null(P_ref)) {
    P_base <- cda_res$post_probs
    if (is.null(P_base) || !is.matrix(P_base) || ncol(P_base) < 2L || nrow(P_base) != n_all) return(cda_res)
    g_lvls <- colnames(P_base); G <- length(g_lvls)
    P_ref <- P_base
    act_m <- as.logical(cda_res$is_active); act_m[is.na(act_m)] <- FALSE
    if (!is.null(cda_res$oof_post_probs) && is.matrix(cda_res$oof_post_probs) && identical(dim(cda_res$oof_post_probs), dim(P_base))) {
      ai <- which(act_m)
      ok_o <- ai[apply(cda_res$oof_post_probs[ai, , drop = FALSE], 1L, function(r) all(is.finite(r)) && sum(r) > 0.5)]
      if (length(ok_o) > 0L) P_ref[ok_o, ] <- cda_res$oof_post_probs[ok_o, , drop = FALSE]
    }
    alpha_p <- if (!is.null(cda_res$prior_alpha_passive) && is.finite(cda_res$prior_alpha_passive)) as.numeric(cda_res$prior_alpha_passive) else 0.0
    if (alpha_p > 0.0 && any(!act_m)) {
      grp_a <- if (!is.null(cda_res$grouping_col)) as.character(cda_res$grouping_col[act_m]) else as.character(df$species_standardized[act_m])
      nk <- vapply(g_lvls, function(gk) max(1.0, as.numeric(sum(grp_a == gk, na.rm = TRUE))), numeric(1L))
      pi_p <- (nk^alpha_p) / sum(nk^alpha_p)
      pas_i <- which(!act_m)
      raw_p <- sweep(pmax(P_ref[pas_i, , drop = FALSE], 1e-12), 2L, pi_p, "/")
      P_ref[pas_i, ] <- raw_p / pmax(rowSums(raw_p), 1e-12)
    }
  }
  g_levels <- colnames(P_ref); G <- length(g_levels)
  act_idx <- which(as.logical(cda_res$is_active))
  grp_chr <- if (!is.null(cda_res$grouping_col)) as.character(cda_res$grouping_col) else as.character(df$species_standardized)
  if (is.null(plaus_mat) && exists(".build_step04_sympatric_matrix", mode = "function") && length(act_idx) >= 2L) {
    plaus_mat <- .build_step04_sympatric_matrix(df, act_idx, grp_chr[act_idx], g_levels)
  }
  bf_pf <- rep(NA_real_, n_all); p_pf_g <- rep(NA_real_, n_all); core_cap <- rep(0L, n_all)
  sym_tx <- if (!is.null(cda_res$sympatric_best_taxon)) as.character(cda_res$sympatric_best_taxon) else rep(NA_character_, n_all)
  sym_pp <- if (!is.null(cda_res$sympatric_posterior_prob)) as.numeric(cda_res$sympatric_posterior_prob) else rep(NA_real_, n_all)
  sym_gd2 <- if (!is.null(cda_res$target_congener_gold_d2)) as.numeric(cda_res$target_congener_gold_d2) else rep(NA_real_, n_all)
  sym_cd2 <- if (!is.null(cda_res$target_congener_can_d2)) as.numeric(cda_res$target_congener_can_d2) else rep(NA_real_, n_all)
  self_cd2 <- rep(NA_real_, n_all)
  d2g <- cda_res$D2_gold_mat; d2c <- cda_res$D2_can_mat
  self_d2 <- if (!is.null(cda_res$self_morph_mahal_d2)) as.numeric(cda_res$self_morph_mahal_d2) else rep(NA_real_, n_all)
  self_df <- if (!is.null(cda_res$self_morph_df)) as.integer(cda_res$self_morph_df) else rep(3L, n_all)
  self_ne <- if (!is.null(cda_res$self_morph_neff)) as.numeric(cda_res$self_morph_neff) else rep(30.0, n_all)
  neff_g <- cda_res$neff_g
  k_can <- max(1L, if (!is.null(cda_res$num_canonical_axes) && is.finite(cda_res$num_canonical_axes)) as.integer(cda_res$num_canonical_axes) else 3L)

  for (i in seq_len(n_all)) {
    ki <- match(grp_chr[i], g_levels); if (is.na(ki) || !all(is.finite(P_ref[i, ]))) next
    oth <- setdiff(seq_len(G), ki)
    if (!is.null(plaus_mat)) oth <- oth[plaus_mat[i, oth]]
    sym_set <- c(ki, oth)
    p_sym_s <- max(sum(P_ref[i, sym_set]), 1e-12)
    p_pf_g[i] <- round(P_ref[i, ki] / p_sym_s, 5)
    if (length(oth) == 0L) next
    best_o <- oth[which.max(P_ref[i, oth])]
    sym_tx[i] <- g_levels[best_o]
    bf_v <- min(9999.0, max(1e-5, P_ref[i, best_o] / max(P_ref[i, ki], 1e-6)))
    bf_pf[i] <- round(bf_v, 3); sym_pp[i] <- round(bf_v / (1.0 + bf_v), 4)
    if (!is.null(d2g) && nrow(d2g) == n_all && ncol(d2g) == G) sym_gd2[i] <- round(d2g[i, best_o], 4)
    if (!is.null(d2c) && nrow(d2c) == n_all && ncol(d2c) == G) sym_cd2[i] <- round(d2c[i, best_o], 4)
    df_i <- if (is.finite(self_df[i]) && self_df[i] >= 1L) self_df[i] else 3L
    ne_s <- if (is.finite(self_ne[i])) self_ne[i] else 30.0
    ne_t <- if (!is.null(neff_g) && (g_levels[best_o] %in% names(neff_g))) as.numeric(neff_g[[g_levels[best_o]]]) else ne_s
    out_g75_full <- is.finite(self_d2[i]) && (self_d2[i] > .chew_hotelling_d2_cut_r(0.75, df_i, ne_s, TRUE))
    in_t80_full <- is.finite(sym_gd2[i]) && (sym_gd2[i] <= .chew_hotelling_d2_cut_r(0.80, df_i, ne_t, TRUE))
    can_c80_t <- stats::qchisq(0.80, df = k_can) * (1.0 + 1.0 / max(4.0, ne_t))
    can_c75_s <- stats::qchisq(0.75, df = k_can) * (1.0 + 1.0 / max(4.0, ne_s))
    in_c80 <- !is.finite(sym_cd2[i]) || (sym_cd2[i] <= can_c80_t)
    self_cd2_i <- if (!is.null(d2c) && nrow(d2c) == n_all && ncol(d2c) == G) as.numeric(d2c[i, ki]) else NA_real_
    if (is.finite(self_cd2_i)) self_cd2[i] <- round(self_cd2_i, 4)
    out_g75_can <- is.finite(self_cd2_i) && (self_cd2_i > can_c75_s) &&
      is.finite(sym_cd2[i]) && (sym_cd2[i] <= can_c80_t) &&
      (!is.finite(sym_gd2[i]) || !is.finite(self_d2[i]) || (sym_gd2[i] < self_d2[i]))
    if ((out_g75_full && in_t80_full && in_c80) || out_g75_can) core_cap[i] <- 1L
  }
  w_a_use <- if (!is.null(cda_res$authority_weight) && length(act_idx) > 0L) as.numeric(cda_res$authority_weight[act_idx]) else rep(1.0, length(act_idx))
  tgt_vec <- ifelse(!is.na(sym_tx) & nzchar(sym_tx), sym_tx, as.character(cda_res$predicted_taxon))
  ob <- compute_organ_block_concordance_r(df, active_idx = act_idx, y_a = grp_chr[act_idx], w_a = w_a_use, g_levels = g_levels, grp_chr = grp_chr, target_tx_vec = tgt_vec)
  cda_res$P_pf_all <- P_ref
  cda_res$bf_prior_free_vs_given <- bf_pf
  cda_res$p_prior_free_given <- p_pf_g
  cda_res$congener_core_capture <- as.integer(core_cap)
  cda_res$sympatric_best_taxon <- sym_tx
  cda_res$sympatric_posterior_prob <- sym_pp
  cda_res$sympatric_bf_vs_given <- bf_pf
  cda_res$target_congener_gold_d2 <- sym_gd2
  cda_res$target_congener_can_d2 <- sym_cd2
  cda_res$self_morph_can_d2 <- self_cd2
  cda_res$num_canonical_axes <- as.integer(k_can)
  cda_res$n_observed_organ_blocks <- as.integer(ob$n_observed_organ_blocks)
  cda_res$n_concordant_organ_blocks <- as.integer(ob$n_concordant_organ_blocks)
  cda_res$retains_given_non_foliar <- as.logical(ob$retains_given_non_foliar)
  cda_res
}

enforce_native_gmm_cluster_floor_r <- function(
  sub_v, X_pcs, cls_sub, unc_sub, z_eval_mat, best_k, best_name,
  min_native_n = 4L, min_native_frac = 0.50
) {
  out <- list(merged_any = FALSE, best_k = as.integer(best_k), cls_sub = cls_sub, unc_sub = unc_sub, z_eval_mat = z_eval_mat, best_name = best_name)
  if (is.null(cls_sub) || best_k < 2L || is.null(sub_v) || !is.data.frame(sub_v) || nrow(sub_v) != length(cls_sub)) return(out)
  is_reass <- if (exists(".is_reassigned_passive_mask", mode = "function")) .is_reassigned_passive_mask(sub_v) else rep(FALSE, nrow(sub_v))
  if (!any(is_reass)) return(out)
  cl_cur <- as.integer(cls_sub); z_cur <- z_eval_mat; merged_any <- FALSE
  repeat {
    u_cl <- sort(unique(stats::na.omit(cl_cur)))
    if (length(u_cl) < 2L) break
    n_tot <- vapply(u_cl, function(ck) sum(cl_cur == ck, na.rm = TRUE), integer(1L))
    n_nat <- vapply(u_cl, function(ck) sum(cl_cur == ck & !is_reass, na.rm = TRUE), integer(1L))
    nat_fr <- n_nat / pmax(1.0, as.numeric(n_tot))
    bad <- which((n_nat < as.integer(min_native_n)) | (nat_fr < as.numeric(min_native_frac)))
    if (length(bad) == 0L) break
    merged_any <- TRUE
    b_loc <- bad[order(nat_fr[bad], n_nat[bad], u_cl[bad])[1L]]
    b_cid <- u_cl[b_loc]
    rem_cl <- u_cl[-b_loc]
    cent_b <- colMeans(X_pcs[which(cl_cur == b_cid), , drop = FALSE], na.rm = TRUE)
    dists <- vapply(rem_cl, function(rc) {
      cr <- colMeans(X_pcs[which(cl_cur == rc), , drop = FALSE], na.rm = TRUE)
      sum((cent_b - cr)^2, na.rm = TRUE)
    }, numeric(1L))
    tgt_cid <- rem_cl[which.min(dists)]
    cl_cur[cl_cur == b_cid] <- tgt_cid
    if (!is.null(z_cur) && is.matrix(z_cur) && ncol(z_cur) >= max(u_cl)) {
      z_cur[, tgt_cid] <- z_cur[, tgt_cid] + z_cur[, b_cid]
      z_cur[, b_cid] <- 0.0
    }
  }
  if (!merged_any) return(out)
  u_fin <- sort(unique(stats::na.omit(cl_cur)))
  cl_fin <- as.integer(match(cl_cur, u_fin))
  z_fin <- if (!is.null(z_cur) && is.matrix(z_cur) && ncol(z_cur) >= max(u_fin)) z_cur[, u_fin, drop = FALSE] else NULL
  unc_fin <- if (length(u_fin) == 1L) rep(0.0, length(cl_fin)) else if (!is.null(z_fin)) (1.0 - apply(z_fin, 1L, max)) else unc_sub
  list(merged_any = TRUE, best_k = as.integer(length(u_fin)), cls_sub = cl_fin, unc_sub = unc_fin, z_eval_mat = z_fin, best_name = paste0(best_name, "_NativeFloorMerged"))
}

attach_step04_misid_capture_cols_r <- function(df, cda_res) {
  n <- if (is.data.frame(df)) nrow(df) else 0L
  if (n == 0L || is.null(cda_res)) return(df)
  num_cols <- c("self_morph_neff", "bf_prior_free_vs_given", "p_prior_free_given", "pf_hgb_posterior_prob", "pf_lda_posterior_prob", "self_morph_can_d2", "target_congener_can_d2")
  for (cn in num_cols) {
    if (!is.null(cda_res[[cn]]) && length(cda_res[[cn]]) == n) df[[cn]] <- as.numeric(cda_res[[cn]])
    else if (!(cn %in% names(df))) df[[cn]] <- rep(NA_real_, n)
  }
  int_cols <- c("congener_core_capture", "n_concordant_organ_blocks", "n_observed_organ_blocks")
  for (cn in int_cols) {
    if (!is.null(cda_res[[cn]]) && length(cda_res[[cn]]) == n) df[[cn]] <- as.integer(cda_res[[cn]])
    else if (!(cn %in% names(df))) df[[cn]] <- rep(NA_integer_, n)
  }
  if (!is.null(cda_res$num_canonical_axes) && is.finite(cda_res$num_canonical_axes)) {
    df$num_canonical_axes <- rep(as.integer(cda_res$num_canonical_axes), n)
  } else if (!("num_canonical_axes" %in% names(df))) {
    df$num_canonical_axes <- rep(NA_integer_, n)
  }
  chr_cols <- c("pf_hgb_predicted_taxon", "pf_lda_predicted_taxon")
  for (cn in chr_cols) {
    if (!is.null(cda_res[[cn]]) && length(cda_res[[cn]]) == n) df[[cn]] <- as.character(cda_res[[cn]])
    else if (!(cn %in% names(df))) df[[cn]] <- rep(NA_character_, n)
  }
  if (!is.null(cda_res$retains_given_non_foliar) && length(cda_res$retains_given_non_foliar) == n) {
    df$retains_given_non_foliar <- as.logical(cda_res$retains_given_non_foliar)
  } else if (!("retains_given_non_foliar" %in% names(df))) {
    df$retains_given_non_foliar <- rep(FALSE, n)
  }
  df
}
