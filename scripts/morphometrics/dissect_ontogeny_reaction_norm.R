if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: scripts/morphometrics/dissect_ontogeny_reaction_norm.R
# Shape-free continuous shoot coordinate recovery and closed-form 3x3 Empirical
# Bayes BLUP ontogenetic reaction-norm homologization (100% leaf retention).
# ==============================================================================

resolve_continuous_shoot_index_r <- function(df) {
  if (is.null(df) || !is.data.frame(df) || nrow(df) == 0L) return(numeric(0))
  n <- nrow(df)
  lz <- if ("leaf_zone" %in% names(df)) tolower(trimws(as.character(df$leaf_zone))) else rep(NA_character_, n)
  zc <- if ("leaf_zone_confidence" %in% names(df)) suppressWarnings(as.numeric(df$leaf_zone_confidence)) else rep(NA_real_, n)
  pbr <- if ("petiole_to_blade_ratio" %in% names(df)) suppressWarnings(as.numeric(df$petiole_to_blade_ratio)) else rep(NA_real_, n)
  bci <- if ("basal_cordate_index" %in% names(df)) suppressWarnings(as.numeric(df$basal_cordate_index)) else rep(0.0, n)
  dc <- if ("dist_from_crown_norm" %in% names(df)) suppressWarnings(as.numeric(df$dist_from_crown_norm)) else rep(NA_real_, n)
  cy_p <- if ("cy_rel_plant_bbox" %in% names(df)) suppressWarnings(as.numeric(df$cy_rel_plant_bbox)) else rep(NA_real_, n)

  s_out <- rep(NA_real_, n)
  has_bi <- !is.na(lz) & (lz %in% c("basal", "cauline")) & is.finite(zc) & (zc >= 0.50) & (zc <= 1.00)
  if (any(has_bi)) {
    p_bas_bi <- ifelse(lz[has_bi] == "basal", zc[has_bi], 1.0 - zc[has_bi])
    s_out[has_bi] <- 1.0 - p_bas_bi
  }

  miss <- which(!is.finite(s_out))
  if (length(miss) > 0L) {
    pr_m <- ifelse(is.finite(pbr[miss]) & (pbr[miss] >= 0.12), pmin(pbr[miss], 3.5), 0.0)
    bc_m <- ifelse(is.finite(bci[miss]) & (bci[miss] > 0.0), pmin(bci[miss], 0.35), 0.0)
    aur_m <- pmax(0.0, pmin(1.0, (0.22 - pr_m) / 0.22)) * bc_m * 2.5
    eta_m <- -0.35 + 2.35 * log1p(pr_m) - 2.10 * aur_m
    dc_ok <- is.finite(dc[miss]); cy_ok <- is.finite(cy_p[miss]); has_pos <- dc_ok | cy_ok
    dc_c <- pmin(1.0, pmax(0.0, ifelse(dc_ok, dc[miss], 0.0)))
    cy_c <- 1.0 - pmin(1.0, pmax(0.0, ifelse(cy_ok, cy_p[miss], 0.0)))
    s_pos <- ifelse(dc_ok & cy_ok, 0.45 * dc_c + 0.55 * cy_c, ifelse(dc_ok, dc_c, cy_c))
    lzm <- lz[miss]; is_caul <- !is.na(lzm) & (lzm == "cauline"); is_bas <- !is.na(lzm) & (lzm == "basal")
    eta_m <- ifelse(has_pos, eta_m + 0.85 * pmax(-1.2, pmin(1.0, (0.32 - s_pos) / 0.32)),
      ifelse(is_caul, pmin(-1.80, eta_m - 1.80), pmax(1.80, eta_m + 1.80)))
    eta_m[is_caul & (eta_m > -0.10)] <- -1.60
    eta_m[is_bas & (eta_m < 0.10)] <- 1.60
    s_out[miss] <- 1.0 - (1.0 / (1.0 + exp(-pmax(-12.0, pmin(12.0, eta_m)))))
  }
  round(pmin(0.98, pmax(0.02, s_out)), 5)
}

fit_apply_step03_ontogenetic_reaction_norms <- function(closed_leaf_df, specimen_df, sym_names = NULL) {
  if (is.null(specimen_df) || !is.data.frame(specimen_df) || nrow(specimen_df) == 0L ||
      is.null(closed_leaf_df) || !is.data.frame(closed_leaf_df) || nrow(closed_leaf_df) == 0L) {
    return(specimen_df)
  }
  n_spec <- nrow(specimen_df)
  n_leaf <- nrow(closed_leaf_df)

  norm_pid <- function(d) {
    if ("plant_individual_id" %in% names(d)) {
      v <- suppressWarnings(as.integer(d$plant_individual_id)); v[is.na(v)] <- 0L; v
    } else rep(0L, nrow(d))
  }
  l_keys <- paste(trimws(as.character(closed_leaf_df$catalogNumber)), norm_pid(closed_leaf_df), sep = "\r")
  s_keys <- paste(trimws(as.character(specimen_df$catalogNumber)), norm_pid(specimen_df), sep = "\r")

  out_l <- if ("is_contour_outlier" %in% names(closed_leaf_df)) (!is.na(closed_leaf_df$is_contour_outlier) & as.logical(closed_leaf_df$is_contour_outlier)) else rep(FALSE, n_leaf)
  typ_l <- if ("is_type_specimen" %in% names(closed_leaf_df)) (!is.na(closed_leaf_df$is_type_specimen) & as.logical(closed_leaf_df$is_type_specimen)) else rep(FALSE, n_leaf)
  eqc_ok <- if ("efa_qc_pass" %in% names(closed_leaf_df)) !(tolower(trimws(as.character(closed_leaf_df$efa_qc_pass))) %in% c("0", "0.0", "false", "f", "no")) else rep(TRUE, n_leaf)
  keep_l <- eqc_ok & ((!out_l) | typ_l)
  s_dev <- resolve_continuous_shoot_index_r(closed_leaf_df)
  grp_l <- split(seq_len(n_leaf), l_keys)

  if (is.null(sym_names) || length(sym_names) == 0L) {
    sym_names <- grep("^[AD][0-9]+$", names(closed_leaf_df), value = TRUE)
  }
  sym_cols <- intersect(as.character(sym_names), intersect(names(closed_leaf_df), names(specimen_df)))
  sol_l <- if ("solidity" %in% names(closed_leaf_df)) suppressWarnings(as.numeric(closed_leaf_df$solidity)) else rep(0.85, n_leaf)
  ar_l <- if ("aspect_ratio" %in% names(closed_leaf_df)) suppressWarnings(as.numeric(closed_leaf_df$aspect_ratio)) else rep(2.0, n_leaf)
  di_l <- if ("dissection_index" %in% names(closed_leaf_df)) suppressWarnings(as.numeric(closed_leaf_df$dissection_index)) else rep(1.2, n_leaf)
  ect1_l <- if ("ECT_PC1" %in% names(closed_leaf_df)) suppressWarnings(as.numeric(closed_leaf_df$ECT_PC1)) else rep(NA_real_, n_leaf)
  log_ar_l <- log(pmin(25.0, pmax(0.25, ifelse(is.finite(ar_l) & ar_l > 0, ar_l, 2.0))))

  # Construct whole-shoot EFA PC1 surrogate strictly from symmetric harmonics (100% taxon-blind)
  efa_pc1_l <- rep(0.0, n_leaf)
  H_mat <- NULL
  has_harm <- rep(FALSE, n_leaf)
  if (length(sym_cols) >= 1L) {
    H_mat <- as.matrix(closed_leaf_df[, sym_cols, drop = FALSE])
    storage.mode(H_mat) <- "double"
    has_harm <- stats::complete.cases(H_mat) & keep_l
    if (sum(has_harm) >= 3L) {
      H_ok <- H_mat[has_harm, , drop = FALSE]
      mu_h <- colMeans(H_ok)
      Hc <- sweep(H_ok, 2L, mu_h, "-")
      sv_h <- tryCatch(svd(Hc, nu = 0L, nv = 1L), error = function(e) NULL)
      if (!is.null(sv_h) && ncol(sv_h$v) >= 1L) {
        v1 <- as.numeric(sv_h$v[, 1L])
        sc1 <- as.numeric(Hc %*% v1)
        if ("A1" %in% sym_cols && stats::sd(sc1) > 1e-10 && stats::sd(H_ok[, "A1"]) > 1e-10) {
          if (isTRUE(suppressWarnings(stats::cor(sc1, -H_ok[, "A1"])) < 0.0)) { v1 <- -v1; sc1 <- -sc1 }
        }
        efa_pc1_l[has_harm] <- sc1
      }
    }
  }

  has_ect1 <- any(is.finite(ect1_l[keep_l]))
  ect1_clean <- ifelse(is.finite(ect1_l), ect1_l, if (has_ect1) stats::median(ect1_l[keep_l], na.rm = TRUE) else 0.0)
  sol_clean <- ifelse(is.finite(sol_l), pmin(1.0, pmax(0.08, sol_l)), 0.85)
  di_clean <- ifelse(is.finite(di_l), pmax(1.0, di_l), 1.20)

  # Assemble unified response matrix Y = [sym_cols, efa_pc1, ect1, solidity, log_ar, dissection_index]
  Y_scalars <- cbind(efa_pc1 = efa_pc1_l, ect1 = ect1_clean, solidity = sol_clean, log_ar = log_ar_l, di = di_clean)
  Y_full <- if (!is.null(H_mat) && any(has_harm)) {
    H_imp <- H_mat
    for (jc in seq_len(ncol(H_imp))) {
      bad_j <- !is.finite(H_imp[, jc])
      if (any(bad_j)) H_imp[bad_j, jc] <- stats::median(H_imp[has_harm, jc], na.rm = TRUE)
    }
    cbind(H_imp, Y_scalars)
  } else {
    Y_scalars
  }
  n_h_cols <- ncol(Y_full) - ncol(Y_scalars)

  # Population quadratic trajectory y_bar(s) = a0 + b0*s + g0*4s(1-s) fitted taxon-blindly on non-Bronze leaves
  det_l <- if ("determiner_tier" %in% names(closed_leaf_df)) tolower(trimws(as.character(closed_leaf_df$determiner_tier))) else rep("", n_leaf)
  non_brz <- eqc_ok & (!out_l) & (det_l != "tier_3_bronze")
  fit_m <- if (sum(non_brz) >= 6L) non_brz else keep_l
  if (sum(fit_m) < 3L) fit_m <- if (sum(eqc_ok) >= 3L) eqc_ok else rep(TRUE, n_leaf)

  phi2_all <- 4.0 * s_dev * (1.0 - s_dev)
  Z_all <- cbind(1.0, s_dev, phi2_all)
  u_lk <- unique(l_keys); m_lk <- match(l_keys, u_lk)
  otu_n_l <- tabulate(m_lk, nbins = length(u_lk))[m_lk]
  sw_f <- 1.0 / sqrt(pmax(1.0, as.numeric(otu_n_l[fit_m])))
  Zf <- Z_all[fit_m, , drop = FALSE] * sw_f
  Yf <- Y_full[fit_m, , drop = FALSE] * sw_f
  # Light ridge on quadratic/linear terms when cohort s_dev range is narrow (e.g. basal-only test fixtures)
  s_sd_fit <- stats::sd(s_dev[fit_m], na.rm = TRUE)
  pop_pen <- if (is.finite(s_sd_fit) && s_sd_fit >= 0.12) diag(c(0.0, 0.25, 1.00)) else diag(c(0.0, 25.0, 50.0))
  B_pop <- tryCatch(
    solve(crossprod(Zf) + pop_pen, crossprod(Zf, Yf)),
    error = function(e) rbind(colMeans(Y_full[fit_m, , drop = FALSE]), matrix(0.0, 2L, ncol(Y_full)))
  )
  R_all <- Y_full - Z_all %*% B_pop

  # Empirical-variance (MoM/REML) shrinkage ratios Lambda = diag(lam0, lam1, lam2) from multi-leaf shoots
  lam0 <- 0.55; lam1 <- 1.50; lam2 <- 3.50
  sc_idx <- n_h_cols + c(1L, 3L, 4L)
  sc_sd <- apply(Y_full[fit_m, sc_idx, drop = FALSE], 2L, stats::sd, na.rm = TRUE)
  sc_sd[!is.finite(sc_sd) | sc_sd < 1e-6] <- 1.0
  R_std <- sweep(R_all[, sc_idx, drop = FALSE], 2L, sc_sd, "/")
  b_ols_l <- list(); sig2_v <- numeric(0); inv_diag_l <- list()
  for (g_i in grp_l) {
    gi <- g_i[keep_l[g_i]]; if (length(gi) < 3L) next
    sp_g <- max(s_dev[gi], na.rm = TRUE) - min(s_dev[gi], na.rm = TRUE); if (!is.finite(sp_g) || sp_g < 0.30) next
    Zg <- Z_all[gi, , drop = FALSE]; Rg <- R_std[gi, , drop = FALSE]
    XtX_i <- tryCatch(solve(crossprod(Zg) + diag(c(1e-4, 1e-3, 1e-2))), error = function(e) NULL)
    if (is.null(XtX_i)) next
    bg <- XtX_i %*% crossprod(Zg, Rg); eg <- Rg - Zg %*% bg
    df_g <- max(1L, nrow(Zg) - 3L)
    sig2_v <- c(sig2_v, mean(colSums(eg^2)) / df_g)
    b_ols_l[[length(b_ols_l) + 1L]] <- bg; inv_diag_l[[length(inv_diag_l) + 1L]] <- diag(XtX_i)
  }
  if (length(b_ols_l) >= 12L) {
    sig2_hat <- max(1e-4, stats::median(sig2_v, na.rm = TRUE))
    inv_m <- rowMeans(do.call(cbind, inv_diag_l), na.rm = TRUE)
    est_lam <- function(row_j, lo, hi, fb) {
      m_j <- do.call(rbind, lapply(b_ols_l, function(b) as.numeric(b[row_j, ])))
      tot_v <- mean(apply(m_j, 2L, stats::var, na.rm = TRUE), na.rm = TRUE)
      tau2 <- tot_v - sig2_hat * inv_m[row_j]
      if (is.finite(tau2) && tau2 > 1e-4) pmin(hi, pmax(lo, sig2_hat / tau2)) else fb
    }
    lam0 <- est_lam(1L, 0.25, 4.00, 0.55); lam1 <- est_lam(2L, 0.35, 6.00, 1.50); lam2 <- est_lam(3L, 0.75, 10.00, 3.50)
  }
  Lambda <- diag(c(lam0, lam1, lam2))
  lz_l <- if ("leaf_zone" %in% names(closed_leaf_df)) tolower(trimws(as.character(closed_leaf_df$leaf_zone))) else rep("basal", n_leaf)
  H_spec <- if (n_h_cols >= 1L) { m <- as.matrix(specimen_df[, sym_cols, drop = FALSE]); storage.mode(m) <- "double"; m } else NULL
  has_sol_c <- "solidity" %in% names(specimen_df); sol_sp <- if (has_sol_c) as.numeric(specimen_df$solidity) else NULL
  has_ar_c <- "aspect_ratio" %in% names(specimen_df); ar_sp <- if (has_ar_c) as.numeric(specimen_df$aspect_ratio) else NULL
  has_di_c <- "dissection_index" %in% names(specimen_df); di_sp <- if (has_di_c) as.numeric(specimen_df$dissection_index) else NULL
  has_mts_c <- "morph_tier_source" %in% names(specimen_df); mts_sp <- if (has_mts_c) as.character(specimen_df$morph_tier_source) else NULL

  blup_chunk_fn <- function(s_idx) {
    ms <- length(s_idx)
    smin_v <- rep(NA_real_, ms); sspan_v <- rep(NA_real_, ms); r2_v <- rep(NA_real_, ms)
    efas_v <- rep(NA_real_, ms); ects_v <- rep(NA_real_, ms); sols_v <- rep(NA_real_, ms)
    ars_v <- rep(NA_real_, ms); midc_v <- rep(NA_real_, ms)
    H_sub <- if (n_h_cols >= 1L) H_spec[s_idx, , drop = FALSE] else NULL
    sol_u <- if (has_sol_c) sol_sp[s_idx] else NULL
    ar_u <- if (has_ar_c) ar_sp[s_idx] else NULL
    di_u <- if (has_di_c) di_sp[s_idx] else NULL
    mts_u <- if (has_mts_c) mts_sp[s_idx] else NULL

    for (k in seq_len(ms)) {
      i <- s_idx[k]; idx_raw <- grp_l[[s_keys[i]]]
      if (is.null(idx_raw) || length(idx_raw) == 0L) next
      idx <- idx_raw[keep_l[idx_raw]]
      if (length(idx) == 0L) idx <- idx_raw[eqc_ok[idx_raw]]
      if (length(idx) == 0L) next

      si <- s_dev[idx]
      s_min_i <- min(si, na.rm = TRUE)
      s_span_i <- max(si, na.rm = TRUE) - s_min_i
      Zi <- Z_all[idx, , drop = FALSE]; Ri <- R_all[idx, , drop = FALSE]
      Vi <- solve(crossprod(Zi) + Lambda)
      Ui <- Vi %*% crossprod(Zi, Ri)

      alpha_i <- as.numeric(B_pop[1L, ] + Ui[1L, ])
      beta_i <- as.numeric(B_pop[2L, ] + Ui[2L, ])
      gamma_i <- as.numeric(B_pop[3L, ] + Ui[3L, ])
      has_span_i <- (length(idx) >= 3L) && is.finite(s_span_i) && (s_span_i >= 0.30)

      smin_v[k] <- round(s_min_i, 4); sspan_v[k] <- round(s_span_i, 4)
      if (isTRUE(has_span_i)) {
        Y_sc_i <- sweep(Y_full[idx, sc_idx, drop = FALSE], 2L, sc_sd, "/")
        Y_hat_i <- sweep(Zi %*% (B_pop[, sc_idx, drop = FALSE] + Ui[, sc_idx, drop = FALSE]), 2L, sc_sd, "/")
        sst_i <- sum(sweep(Y_sc_i, 2L, colMeans(Y_sc_i), "-")^2)
        sse_i <- sum((Y_sc_i - Y_hat_i)^2)
        r2_v[k] <- if (is.finite(sst_i) && sst_i > 1e-8 && is.finite(sse_i)) round(max(0.0, min(1.0, 1.0 - sse_i / sst_i)), 5) else NA_real_
        efas_v[k] <- round(beta_i[n_h_cols + 1L], 5)
        ects_v[k] <- if (has_ect1) round(beta_i[n_h_cols + 2L], 5) else NA_real_
        sols_v[k] <- round(beta_i[n_h_cols + 3L], 5); ars_v[k] <- round(beta_i[n_h_cols + 4L], 5)
        midc_v[k] <- round(gamma_i[n_h_cols + 3L], 5)
      }

      if (isTRUE(has_span_i) && is.finite(s_min_i) && s_min_i > 0.35 && s_min_i <= 0.65) {
        if (n_h_cols >= 1L && any(has_harm[idx])) H_sub[k, ] <- round(alpha_i[seq_len(n_h_cols)], 6)
        if (has_sol_c) sol_u[k] <- round(min(1.0, max(0.10, alpha_i[n_h_cols + 3L])), 4)
        if (has_ar_c) ar_u[k] <- round(min(25.0, max(0.35, exp(alpha_i[n_h_cols + 4L]))), 4)
        if (has_di_c) di_u[k] <- round(max(1.0, alpha_i[n_h_cols + 5L]), 4)
      } else if (length(idx) >= 2L && any(si > 0.35 & si <= 0.65) && any(si <= 0.35)) {
        s_ref <- stats::median(si[si <= 0.35])
        phi_ref <- 4.0 * s_ref * (1.0 - s_ref)
        w0 <- exp(-((pmax(0.0, si - s_ref) / 0.36)^4))
        w0[si > 0.65] <- 0.0
        if (sum(w0) > 1e-8) {
          w0 <- w0 / sum(w0)
          ds <- si - s_ref; dphi <- phi2_all[idx] - phi_ref
          if (n_h_cols >= 1L && all(has_harm[idx])) {
            Y_sub_h <- Y_full[idx, seq_len(n_h_cols), drop = FALSE]
            Y_tr_h <- Y_sub_h - tcrossprod(ds, beta_i[seq_len(n_h_cols)]) - tcrossprod(dphi, gamma_i[seq_len(n_h_cols)])
            H_sub[k, ] <- round(as.numeric(crossprod(w0, Y_tr_h)), 6)
          }
        }
      }
      all_caul_i <- all(!is.na(lz_l[idx]) & lz_l[idx] == "cauline")
      if (has_mts_c) mts_u[k] <- if (isTRUE(all_caul_i) || (is.finite(s_min_i) && s_min_i > 0.65)) "Cauline_Only_Fallback" else "Basal_Rosette"
    }
    list(smin = smin_v, sspan = sspan_v, r2 = r2_v, efas = efas_v, ects = ects_v, sols = sols_v,
         ars = ars_v, midc = midc_v, H = H_sub, sol = sol_u, ar = ar_u, di = di_u, mts = mts_u)
  }

  n_w <- if (n_spec >= 96L && exists("resolve_packera_workers", mode = "function")) resolve_packera_workers(64L, ceiling(n_spec / 64L)) else 1L
  if (n_w > 1L && exists("packera_mclapply", mode = "function")) {
    ch_l <- packera_mclapply(parallel::splitIndices(n_spec, min(n_spec, n_w)), blup_chunk_fn, mc.cores = n_w)
    uv <- function(nm) unlist(lapply(ch_l, `[[`, nm), use.names = FALSE)
    res_b <- list(smin = uv("smin"), sspan = uv("sspan"), r2 = uv("r2"), efas = uv("efas"), ects = uv("ects"),
      sols = uv("sols"), ars = uv("ars"), midc = uv("midc"),
      H = if (n_h_cols >= 1L) do.call(rbind, lapply(ch_l, `[[`, "H")) else NULL,
      sol = if (has_sol_c) uv("sol") else NULL, ar = if (has_ar_c) uv("ar") else NULL,
      di = if (has_di_c) uv("di") else NULL, mts = if (has_mts_c) uv("mts") else NULL)
  } else {
    res_b <- blup_chunk_fn(seq_len(n_spec))
  }

  specimen_df$ontogeny_s_min <- res_b$smin
  specimen_df$ontogeny_s_span <- res_b$sspan
  specimen_df$ontogeny_blup_r2 <- res_b$r2
  specimen_df$ontogeny_efa_slope_pc1 <- res_b$efas
  specimen_df$ontogeny_ect_slope_pc1 <- res_b$ects
  specimen_df$ontogeny_solidity_slope <- res_b$sols
  specimen_df$ontogeny_ar_slope <- res_b$ars
  specimen_df$ontogeny_mid_curvature <- res_b$midc
  if (n_h_cols >= 1L && !is.null(res_b$H)) specimen_df[, sym_cols] <- res_b$H
  if (has_sol_c) specimen_df$solidity <- res_b$sol
  if (has_ar_c) specimen_df$aspect_ratio <- res_b$ar
  if (has_di_c) specimen_df$dissection_index <- res_b$di
  if (has_mts_c) specimen_df$morph_tier_source <- res_b$mts
  specimen_df
}
