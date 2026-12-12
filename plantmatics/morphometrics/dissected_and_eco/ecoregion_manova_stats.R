if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/morphometrics/dissected_and_eco/ecoregion_manova_stats.R
# Weighted parametric MANOVA (Pillai/Wilks) and pairwise Hotelling T^2 helpers
# ==============================================================================

.resolve_default_manova_features <- function(df, feature_cols = NULL) {
  if (is.null(df) || nrow(df) == 0L) return(character(0))
  cand <- if (!is.null(feature_cols) && length(feature_cols) > 0L) {
    as.character(feature_cols)
  } else {
    c(
      paste0("PC", seq_len(5)),
      paste0("ECT_PC", seq_len(3)),
      "petiole_to_blade_ratio_std",
      "scape_to_basal_leaf_ratio_std",
      "aspect_ratio_std",
      "solidity_std"
    )
  }
  avail <- intersect(unique(cand), names(df))
  if (length(avail) == 0L) avail <- intersect(c(paste0("PC", seq_len(5)), paste0("ECT_PC", seq_len(3))), names(df))
  avail
}

.fit_weighted_manova_stats <- function(Y_mat, grp_vec, w_vec, cov_vec = NULL) {
  grp_fac <- droplevels(factor(as.character(grp_vec)))
  g_k <- nlevels(grp_fac); n_obs <- nrow(Y_mat)
  if (g_k < 2L || ncol(Y_mat) < 1L) return(NULL)

  w_pos <- suppressWarnings(as.numeric(w_vec))
  w_pos[!is.finite(w_pos) | w_pos <= 0] <- 1.0
  w_pos <- w_pos / max(mean(w_pos), 1e-12)
  n_eff_kish <- (sum(w_pos)^2) / max(sum(w_pos^2), 1e-12)

  # Condition on species_standardized when non-aliased with grp_fac (Type-II partial effect)
  use_cov <- FALSE; cov_fac <- NULL; model_cond <- "unconditioned"
  if (!is.null(cov_vec) && length(cov_vec) == n_obs) {
    cv_chr <- trimws(as.character(cov_vec)); cv_chr[is.na(cv_chr) | !nzchar(cv_chr)] <- "Unknown"
    cf_cand <- droplevels(factor(cv_chr))
    if (nlevels(cf_cand) >= 2L) {
      rk_cov <- qr(stats::model.matrix(~ cf_cand))$rank
      rk_full_chk <- qr(stats::model.matrix(~ cf_cand + grp_fac))$rank
      if (rk_full_chk > rk_cov && (n_obs - rk_full_chk) >= 2L) {
        use_cov <- TRUE; cov_fac <- cf_cand; model_cond <- "conditioned_on_species"
      } else {
        model_cond <- "unconditioned_species_aliased"
      }
    }
  }
  rk_mod <- if (use_cov) qr(stats::model.matrix(~ cov_fac + grp_fac))$rank else g_k
  df_h <- if (use_cov) (rk_mod - qr(stats::model.matrix(~ cov_fac))$rank) else (g_k - 1L)
  df_res <- n_obs - rk_mod
  if (df_h < 1L || df_res < 1L) return(NULL)

  sds <- apply(Y_mat, 2, stats::sd, na.rm = TRUE)
  keep_sd <- is.finite(sds) & (sds > 1e-7)
  if (!any(keep_sd)) return(NULL)
  Y_use <- Y_mat[, keep_sd, drop = FALSE]
  p_cap <- max(1L, df_res - 1L)
  if (ncol(Y_use) > p_cap) Y_use <- Y_use[, seq_len(p_cap), drop = FALSE]

  lm_pre <- tryCatch(if (use_cov) stats::lm(Y_use ~ cov_fac + grp_fac, weights = w_pos) else stats::lm(Y_use ~ grp_fac, weights = w_pos), error = function(e) NULL)
  if (is.null(lm_pre)) return(NULL)
  res_mat <- as.matrix(stats::residuals(lm_pre)) * sqrt(w_pos)
  qr_e <- qr(res_mat, tol = 1e-6)
  if (qr_e$rank < 1L) return(NULL)
  if (qr_e$rank < ncol(Y_use)) Y_use <- Y_use[, sort(qr_e$pivot[seq_len(qr_e$rank)]), drop = FALSE]

  p_dim <- ncol(Y_use); s_rank <- min(p_dim, df_h)
  if (p_dim >= 2L) {
    m_fit <- tryCatch(if (use_cov) stats::manova(Y_use ~ cov_fac + grp_fac, weights = w_pos) else stats::manova(Y_use ~ grp_fac, weights = w_pos), error = function(e) NULL)
    if (is.null(m_fit)) return(NULL)
    s_pil <- tryCatch(summary(m_fit, test = "Pillai")$stats, error = function(e) NULL)
    s_wlk <- tryCatch(summary(m_fit, test = "Wilks")$stats, error = function(e) NULL)
    s_hl  <- tryCatch(summary(m_fit, test = "Hotelling-Lawley")$stats, error = function(e) NULL)
    if (is.null(s_pil) || is.null(s_wlk) || nrow(s_pil) < 1L) return(NULL)
    r_idx <- if (use_cov && "grp_fac" %in% rownames(s_pil)) match("grp_fac", rownames(s_pil)) else if (use_cov && nrow(s_pil) >= 2L) 2L else 1L
    pillai_v <- pmax(0.0, as.numeric(s_pil[r_idx, "Pillai"]))
    wilks_l  <- pmin(1.0, pmax(0.0, as.numeric(s_wlk[r_idx, "Wilks"])))
    hl_u     <- if (!is.null(s_hl) && "Hotelling-Lawley" %in% colnames(s_hl) && nrow(s_hl) >= r_idx) pmax(0.0, as.numeric(s_hl[r_idx, "Hotelling-Lawley"])) else pillai_v / max(1.0 - min(pillai_v, 1.0 - 1e-12), 1e-12)
    approx_f <- pmax(0.0, as.numeric(s_pil[r_idx, "approx F"]))
    num_df   <- as.numeric(s_pil[r_idx, "num Df"])
    den_df   <- as.numeric(s_pil[r_idx, "den Df"])
    p_val    <- pmin(1.0, pmax(0.0, as.numeric(s_pil[r_idx, "Pr(>F)"])))
  } else {
    aov_1 <- tryCatch(stats::anova(if (use_cov) stats::lm(Y_use[, 1] ~ cov_fac + grp_fac, weights = w_pos) else stats::lm(Y_use[, 1] ~ grp_fac, weights = w_pos)), error = function(e) NULL)
    if (is.null(aov_1) || nrow(aov_1) < 2L) return(NULL)
    r_idx <- if (use_cov && "grp_fac" %in% rownames(aov_1)) match("grp_fac", rownames(aov_1)) else 1L
    ss_eff <- pmax(0.0, as.numeric(aov_1[r_idx, "Sum Sq"])); ss_res <- pmax(1e-12, as.numeric(aov_1[nrow(aov_1), "Sum Sq"]))
    pillai_v <- ss_eff / (ss_eff + ss_res); wilks_l <- ss_res / (ss_eff + ss_res); hl_u <- ss_eff / ss_res
    approx_f <- pmax(0.0, as.numeric(aov_1[r_idx, "F value"])); num_df <- as.numeric(aov_1[r_idx, "Df"])
    den_df <- as.numeric(aov_1[nrow(aov_1), "Df"]); p_val <- pmin(1.0, pmax(0.0, as.numeric(aov_1[r_idx, "Pr(>F)"])))
  }

  # Kish N_eff residual degrees of freedom adjustment when authority/spatial weights are non-uniform
  df_res_eff <- max(1.0, n_eff_kish - as.numeric(rk_mod))
  if (is.finite(df_res_eff) && df_res_eff < (df_res - 1e-4) && s_rank >= 1L) {
    num_k <- as.numeric(p_dim) * as.numeric(df_h)
    den_k <- as.numeric(s_rank) * max(as.numeric(s_rank) + 2.0, df_res_eff - as.numeric(p_dim) + as.numeric(s_rank))
    f_k <- (den_k / max(num_k, 1.0)) * (pillai_v / max(as.numeric(s_rank) - pillai_v, 1e-12))
    if (is.finite(f_k) && f_k >= 0.0) {
      approx_f <- f_k; num_df <- num_k; den_df <- den_k
      p_val <- pmin(1.0, pmax(0.0, stats::pf(f_k, df1 = num_k, df2 = den_k, lower.tail = FALSE)))
    }
  }

  p_eta2 <- min(1.0, max(0.0, pillai_v / max(1L, s_rank)))
  hot_t2 <- pmax(0.0, df_res * hl_u)
  mahal_d <- NA_real_; mahal_d2_unb <- NA_real_; mahal_d_unb <- NA_real_
  if (g_k == 2L) {
    lvls <- levels(grp_fac)
    w1 <- w_pos[grp_fac == lvls[1]]; w2 <- w_pos[grp_fac == lvls[2]]
    w1_sum <- sum(w1); w2_sum <- sum(w2)
    d2_samp <- max(0.0, hot_t2 * (w1_sum + w2_sum) / max(w1_sum * w2_sum, 1e-12))
    mahal_d <- sqrt(d2_samp)
    # Lachenbruch & Mickey (1968) unbiased Mahalanobis D^2 using Kish effective sample sizes
    n1_eff <- max(1.0, (w1_sum^2) / max(sum(w1^2), 1e-12)); n2_eff <- max(1.0, (w2_sum^2) / max(sum(w2^2), 1e-12))
    n_tot_eff <- n1_eff + n2_eff
    bias_fac <- max(0.0, n_tot_eff - as.numeric(p_dim) - 3.0) / max(1.0, n_tot_eff - 2.0)
    mahal_d2_unb <- max(0.0, bias_fac * d2_samp - as.numeric(p_dim) * (1.0 / n1_eff + 1.0 / n2_eff))
    mahal_d_unb <- sqrt(mahal_d2_unb)
  }

  list(
    n_groups = g_k, n_obs = n_obs, n_eff_kish = n_eff_kish, n_features = p_dim, active_features = colnames(Y_use),
    pillai_trace = pillai_v, wilks_lambda = wilks_l, hotelling_t2 = hot_t2, mahalanobis_d = mahal_d,
    mahalanobis_d2_unbiased = mahal_d2_unb, mahalanobis_d_unbiased = mahal_d_unb,
    approx_F = approx_f, num_df = num_df, den_df = den_df, partial_eta2 = p_eta2, p_value = p_val,
    conditioned_on_species = use_cov, model_conditioning = model_cond, cov_fac_used = cov_fac
  )
}

.compute_deme_block_manova_perm_p_r <- function(Y_use, grp_fac, w_pos, coords_sub = NULL, cov_fac = NULL, obs_pillai = 0.0, B = 199L, seed = 42L, deme_radius_km = 15.0) {
  n_obs <- nrow(Y_use); p_dim <- ncol(Y_use)
  if (n_obs < 4L || p_dim < 1L || nlevels(grp_fac) < 2L) return(NA_real_)
  sw <- sqrt(w_pos); use_cov <- !is.null(cov_fac) && nlevels(cov_fac) >= 2L
  X0 <- sw * (if (use_cov) stats::model.matrix(~ cov_fac) else matrix(1.0, n_obs, 1L))
  q0_qr <- qr(X0); Q0 <- qr.Q(q0_qr)[, seq_len(q0_qr$rank), drop = FALSE]
  Xg <- sw * stats::model.matrix(~ grp_fac)[, -1L, drop = FALSE]
  Xg_perp <- Xg - Q0 %*% crossprod(Q0, Xg)
  qg_qr <- qr(Xg_perp); if (qg_qr$rank < 1L) return(NA_real_)
  Qg <- qr.Q(qg_qr)[, seq_len(qg_qr$rank), drop = FALSE]
  lm0 <- tryCatch(if (use_cov) stats::lm(Y_use ~ cov_fac, weights = w_pos) else stats::lm(Y_use ~ 1, weights = w_pos), error = function(e) NULL)
  if (is.null(lm0)) return(NA_real_)
  E0 <- as.matrix(stats::residuals(lm0))
  deme_b <- if (!is.null(coords_sub) && exists("build_taxon_blind_gathering_deme_folds", mode = "function")) {
    tryCatch(build_taxon_blind_gathering_deme_folds(coords_sub, n_obs = n_obs, deme_radius_km = deme_radius_km), error = function(e) seq_len(n_obs))
  } else seq_len(n_obs)
  str_v <- if (use_cov) as.character(cov_fac) else rep("ALL", n_obs)
  str_blks <- lapply(split(seq_len(n_obs), str_v), function(ig) list(idx = ig, blks = unname(split(ig, deme_b[ig]))))
  had_s <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE); old_s <- if (had_s) get(".Random.seed", envir = .GlobalEnv, inherits = FALSE) else NULL
  on.exit({ if (had_s) assign(".Random.seed", old_s, envir = .GlobalEnv) else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv) }, add = TRUE)
  set.seed(as.integer(seed)); B_n <- max(19L, as.integer(B)); ge_cnt <- 0L
  jitter_I <- diag(1e-10, nrow = p_dim, ncol = p_dim)
  for (b in seq_len(B_n)) {
    p_idx <- integer(n_obs)
    for (sb in str_blks) {
      nb <- length(sb$blks)
      p_idx[sb$idx] <- if (nb >= 2L) unlist(sb$blks[sample.int(nb)], use.names = FALSE) else sb$idx[sample.int(length(sb$idx))]
    }
    Ep <- E0[p_idx, , drop = FALSE] * sw; Yw <- Ep - Q0 %*% crossprod(Q0, Ep)
    Ab <- crossprod(Qg, Yw); Tb <- crossprod(Yw) + jitter_I
    pil_b <- tryCatch({ Rt <- chol(Tb); sum(forwardsolve(t(Rt), t(Ab))^2) }, error = function(e) NA_real_)
    if (is.finite(pil_b) && pil_b >= (obs_pillai - 1e-12)) ge_cnt <- ge_cnt + 1L
  }
  round((1.0 + ge_cnt) / (B_n + 1.0), 5)
}

.eval_manova_factor_and_pairwise <- function(
  spec, df, avail_cols, n, has_positive_anchors, auth_w, is_t1,
  has_pcs, is_pas_row, is_cln_row, is_type_row, quar_mask, sort_group_levels
) {
  g_raw <- spec$vec
  min_n <- as.integer(spec$min_n)
  geo_ok_spec <- if (identical(spec$name, "regional_group")) !quar_mask else rep(TRUE, n)
  if (length(unique(g_raw[!is.na(g_raw) & geo_ok_spec])) < 2L) return(NULL)

  # Enforce strict Tier_1/Tier_2 authority anchor split when positive anchors exist
  if (has_positive_anchors) {
    cand_mask <- !is.na(g_raw) & has_pcs & is_t1 & (auth_w > 0) & geo_ok_spec
    tab_c <- table(g_raw[cand_mask])
    act_lvls <- sort_group_levels(names(tab_c[tab_c >= min_n]))
    if (length(act_lvls) < 2L) {
      cand_alt <- !is.na(g_raw) & has_pcs & (auth_w > 0) & geo_ok_spec
      tab_alt <- table(g_raw[cand_alt])
      if (sum(tab_alt >= min_n) >= 2L) {
        cand_mask <- cand_alt
        act_lvls <- sort_group_levels(names(tab_alt[tab_alt >= min_n]))
      }
    }
    w_use <- auth_w
  } else {
    cand_mask <- !is.na(g_raw) & has_pcs & is_t1 & !is_pas_row & !is_cln_row & geo_ok_spec
    tab_c <- table(g_raw[cand_mask])
    act_lvls <- sort_group_levels(names(tab_c[tab_c >= min_n]))
    if (length(act_lvls) < 2L) {
      cand_alt <- !is.na(g_raw) & has_pcs & !is_pas_row & !is_cln_row & geo_ok_spec
      tab_alt <- table(g_raw[cand_alt])
      if (sum(tab_alt >= min_n) >= 2L) {
        cand_mask <- cand_alt
        act_lvls <- sort_group_levels(names(tab_alt[tab_alt >= min_n]))
      }
    }
    w_use <- rep(1.0, n)
  }

  if (length(act_lvls) < 2L) return(NULL)
  is_train <- cand_mask & (g_raw %in% act_lvls) & geo_ok_spec
  if (has_positive_anchors && exists("compute_spatial_balance_weights", mode = "function")) w_use <- auth_w * compute_spatial_balance_weights(df, active_mask = is_train, recompute = TRUE)

  X_full <- as.matrix(df[, avail_cols, drop = FALSE])
  storage.mode(X_full) <- "double"
  for (j in seq_len(ncol(X_full))) {
    na_j <- !is.finite(X_full[, j])
    if (any(na_j)) {
      tr_ok <- is_train & !na_j
      fill_v <- if (any(tr_ok)) stats::weighted.mean(X_full[tr_ok, j], w = pmax(w_use[tr_ok], 1e-6)) else 0.0
      X_full[na_j, j] <- fill_v
    }
  }

  X_tr_m <- X_full[is_train, , drop = FALSE]
  if (!is.null(attr(df, "raw_pc_variances"))) attr(X_tr_m, "raw_pc_variances") <- attr(df, "raw_pc_variances")
  sel_cols <- if (exists("select_morphometric_subspace", mode = "function")) {
    suppressMessages(select_morphometric_subspace(X_tr_m, group_vec = g_raw[is_train], allow_supervised_f = FALSE))
  } else {
    n_min_g <- min(as.integer(table(g_raw[is_train])))
    p_max_wt <- if (n_min_g >= 6L) max(2L, floor(n_min_g / 3L)) else ncol(X_full)
    avail_cols[seq_len(min(length(avail_cols), p_max_wt))]
  }
  X_sub <- X_full[, sel_cols, drop = FALSE]
  tab_post <- table(g_raw[is_train])
  act_lvls <- sort_group_levels(names(tab_post[tab_post >= min_n]))
  if (length(act_lvls) < 2L) return(NULL)
  is_train <- is_train & (g_raw %in% act_lvls)

  act_idx <- which(is_train)
  Y_act <- X_sub[act_idx, , drop = FALSE]
  g_act <- factor(g_raw[act_idx], levels = act_lvls)
  w_act <- w_use[act_idx]
  cov_act <- if (identical(spec$name, "regional_group") && ("species_standardized" %in% names(df))) as.character(df$species_standardized[act_idx]) else NULL

  omni <- .fit_weighted_manova_stats(Y_act, g_act, w_act, cov_vec = cov_act)
  if (is.null(omni)) return(NULL)

  is_post_sel_gmm <- identical(spec$name, "gmm_cluster")
  w_act_n <- pmax(1e-6, suppressWarnings(as.numeric(w_act))); w_act_n[!is.finite(w_act_n)] <- 1.0; w_act_n <- w_act_n / max(mean(w_act_n), 1e-12)
  man_b_env <- suppressWarnings(as.integer(Sys.getenv("PLANTMATICS_GMM_BOOT_B", unset = "")))
  man_b_eff <- if (is.finite(man_b_env) && man_b_env >= 9L) as.integer(man_b_env) else 199L
  perm_p_v <- if (is_post_sel_gmm) NA_real_ else .compute_deme_block_manova_perm_p_r(
    Y_act[, omni$active_features, drop = FALSE], g_act, w_act_n, coords_sub = df[act_idx, , drop = FALSE],
    cov_fac = omni$cov_fac_used, obs_pillai = omni$pillai_trace, B = man_b_eff, seed = 42L, deme_radius_km = 15.0
  )
  grp_row <- data.frame(
    grouping_factor = spec$name,
    factor_label = spec$label,
    n_groups = as.integer(omni$n_groups),
    n_active_vouchers = as.integer(omni$n_obs),
    n_eff_kish = round(omni$n_eff_kish, 3),
    n_features = as.integer(omni$n_features),
    active_features = paste(omni$active_features, collapse = ";"),
    model_conditioning = as.character(omni$model_conditioning),
    pillai_trace = round(omni$pillai_trace, 6),
    wilks_lambda = round(omni$wilks_lambda, 6),
    approx_F = if (is_post_sel_gmm) NA_real_ else round(omni$approx_F, 5),
    num_df = if (is_post_sel_gmm) NA_real_ else round(omni$num_df, 3),
    den_df = if (is_post_sel_gmm) NA_real_ else round(omni$den_df, 3),
    partial_eta2 = round(omni$partial_eta2, 6),
    p_value = if (is_post_sel_gmm) NA_real_ else signif(omni$p_value, 6),
    perm_p = if (is_post_sel_gmm) NA_real_ else perm_p_v,
    q_value = NA_real_,
    stringsAsFactors = FALSE
  )

  comb_mat <- utils::combn(length(act_lvls), 2L)
  n_pairs <- ncol(comb_mat)
  eval_one_pair <- function(p_idx) {
    g1 <- act_lvls[comb_mat[1L, p_idx]]
    g2 <- act_lvls[comb_mat[2L, p_idx]]
    m_pair <- (g_act == g1) | (g_act == g2)
    n1 <- sum(g_act == g1); n2 <- sum(g_act == g2)
    pw_stat <- .fit_weighted_manova_stats(
      Y_act[m_pair, omni$active_features, drop = FALSE], droplevels(g_act[m_pair]), w_act[m_pair],
      cov_vec = if (!is.null(cov_act)) cov_act[m_pair] else NULL
    )
    if (is.null(pw_stat)) return(NULL)
    data.frame(
      grouping_factor = spec$name, group_1 = g1, group_2 = g2, contrast = paste(g1, "vs", g2),
      n_1 = as.integer(n1), n_2 = as.integer(n2), n_features = as.integer(pw_stat$n_features),
      hotelling_t2 = round(pw_stat$hotelling_t2, 5), mahalanobis_d = round(pw_stat$mahalanobis_d, 5),
      mahalanobis_d2_unbiased = round(pw_stat$mahalanobis_d2_unbiased, 5), mahalanobis_d_unbiased = round(pw_stat$mahalanobis_d_unbiased, 5),
      pillai_trace = round(pw_stat$pillai_trace, 6), wilks_lambda = round(pw_stat$wilks_lambda, 6),
      approx_F = if (is_post_sel_gmm) NA_real_ else round(pw_stat$approx_F, 5),
      num_df = if (is_post_sel_gmm) NA_real_ else round(pw_stat$num_df, 3),
      den_df = if (is_post_sel_gmm) NA_real_ else round(pw_stat$den_df, 3),
      partial_eta2 = round(pw_stat$partial_eta2, 6),
      p_value = if (is_post_sel_gmm) NA_real_ else signif(pw_stat$p_value, 6),
      q_value = NA_real_, stringsAsFactors = FALSE
    )
  }
  n_pw_cores <- if (n_pairs >= 4L && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(64L, n_pairs) else 1L
  raw_pairs <- if (n_pw_cores > 1L && exists("plantmatics_par_lapply", mode = "function")) {
    plantmatics_par_lapply(seq_len(n_pairs), eval_one_pair, mc.cores = n_pw_cores, mc.preschedule = FALSE)
  } else {
    lapply(seq_len(n_pairs), eval_one_pair)
  }
  pw_fac_df <- NULL
  pair_list_factor <- Filter(Negate(is.null), raw_pairs)
  if (length(pair_list_factor) > 0L) {
    pw_fac_df <- do.call(rbind, pair_list_factor)
    fin_pw <- is.finite(pw_fac_df$p_value)
    if (any(fin_pw)) pw_fac_df$q_value[fin_pw] <- signif(stats::p.adjust(pw_fac_df$p_value[fin_pw], method = "BH"), 6)
  }
  list(group_row = grp_row, pairwise_df = pw_fac_df)
}
