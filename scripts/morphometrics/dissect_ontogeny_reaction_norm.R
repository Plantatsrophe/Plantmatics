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

.reconstruct_basal_contour_scalars_s03 <- function(h_vec, sym_cols, nb_pts = 120L) {
  if (length(h_vec) == 0L || length(sym_cols) == 0L || any(!is.finite(h_vec))) return(NULL)
  names(h_vec) <- sym_cols
  h_idx <- suppressWarnings(as.integer(gsub("[^0-9]", "", sym_cols)))
  if (!any(is.finite(h_idx) & h_idx >= 1L)) return(NULL)
  nb_h <- max(h_idx[is.finite(h_idx)], na.rm = TRUE)
  an <- bn <- cn <- dn <- numeric(nb_h)
  for (h in seq_len(nb_h)) {
    ca <- paste0("A", h); cd <- paste0("D", h)
    if (ca %in% sym_cols) an[h] <- as.numeric(h_vec[[ca]])
    if (cd %in% sym_cols) dn[h] <- as.numeric(h_vec[[cd]])
  }
  xy <- if (requireNamespace("Momocs", quietly = TRUE)) {
    tryCatch(as.matrix(Momocs::efourier_i(list(an = an, bn = bn, cn = cn, dn = dn, ao = 0.0, co = 0.0), nb.h = nb_h, nb.pts = as.integer(nb_pts))), error = function(e) NULL)
  } else NULL
  if (is.null(xy) || !is.matrix(xy) || nrow(xy) < 12L) {
    th <- seq(0.0, 2.0 * pi, length.out = as.integer(nb_pts) + 1L)[-(as.integer(nb_pts) + 1L)]
    ang <- outer(th, seq_len(nb_h), "*")
    xy <- cbind(as.numeric(cos(ang) %*% an), as.numeric(sin(ang) %*% dn))
  }
  if (any(!is.finite(xy))) return(NULL)
  x <- xy[, 1L]; y <- xy[, 2L]
  area_p <- abs(0.5 * sum(x * c(y[-1L], y[1L]) - y * c(x[-1L], x[1L])))
  perim_p <- sum(sqrt(diff(c(x, x[1L]))^2 + diff(c(y, y[1L]))^2))
  if (!is.finite(area_p) || area_p <= 1e-6 || !is.finite(perim_p) || perim_p <= 1e-6) return(NULL)
  ch <- grDevices::chull(x, y); xh <- x[ch]; yh <- y[ch]
  area_ch <- abs(0.5 * sum(xh * c(yh[-1L], yh[1L]) - yh * c(xh[-1L], xh[1L])))
  if (!is.finite(area_ch) || area_ch <= 1e-6) return(NULL)
  sol <- area_p / area_ch; rx <- diff(range(x)); ry <- diff(range(y))
  if (!is.finite(sol) || sol < 0.08 || sol > 1.02 || ry <= 1e-6 || rx <= 1e-6) return(NULL)
  list(solidity = min(1.0, max(0.10, sol)), aspect_ratio = min(25.0, max(0.35, rx / ry)),
       dissection_index = max(1.0, perim_p / (2.0 * sqrt(pi * area_p))))
}

.fit_taxon_stratified_b_pop_s03 <- function(Z_all, Y_mat, s_dev, fit_mask, sp_vec, grp_l, sw_all, shrink_n0 = 15.0) {
  q <- ncol(Y_mat); idx_g <- which(fit_mask)
  if (length(idx_g) < 3L || q == 0L) {
    B0 <- if (length(idx_g) >= 1L && q >= 1L) rbind(colMeans(Y_mat[idx_g, , drop = FALSE], na.rm = TRUE), matrix(0.0, 2L, q)) else matrix(0.0, 3L, q)
    return(list(B_global = B0, by_taxon = list()))
  }
  sw_f <- sw_all[idx_g]; Zf <- Z_all[idx_g, , drop = FALSE] * sw_f; Yf <- Y_mat[idx_g, , drop = FALSE] * sw_f
  s_sd <- stats::sd(s_dev[idx_g], na.rm = TRUE)
  pop_pen <- if (is.finite(s_sd) && s_sd >= 0.12) diag(c(0.0, 0.25, 1.00)) else diag(c(0.0, 25.0, 50.0))
  B_global <- tryCatch(solve(crossprod(Zf) + pop_pen, crossprod(Zf, Yf)),
    error = function(e) rbind(colMeans(Y_mat[idx_g, , drop = FALSE], na.rm = TRUE), matrix(0.0, 2L, q)))
  by_tax <- list()
  valid_sp <- !is.na(sp_vec) & nzchar(sp_vec) & !grepl("^(indet|sp\\.?|unknown|unassigned)$", sp_vec, ignore.case = TRUE)
  u_sp <- unique(sp_vec[idx_g[valid_sp[idx_g]]])
  if (length(u_sp) >= 1L) {
    shoot_sp <- vapply(grp_l, function(gi) { g_ok <- gi[fit_mask[gi] & valid_sp[gi]]; if (length(g_ok) >= 2L) sp_vec[g_ok[1L]] else "" }, character(1L))
    for (tx in u_sp) {
      n_multi_k <- sum(shoot_sp == tx); ik <- idx_g[sp_vec[idx_g] == tx]
      if (n_multi_k < 1L || length(ik) < 3L) next
      sw_k <- sw_all[ik]; Zk <- Z_all[ik, , drop = FALSE] * sw_k; Yk <- Y_mat[ik, , drop = FALSE] * sw_k
      sd_k <- stats::sd(s_dev[ik], na.rm = TRUE)
      pen_k <- if (is.finite(sd_k) && sd_k >= 0.10) diag(c(0.0, 0.25, 1.00)) else diag(c(0.0, 25.0, 50.0))
      B_k_hat <- tryCatch(solve(crossprod(Zk) + pen_k, crossprod(Zk, Yk) + pen_k %*% B_global), error = function(e) B_global)
      w_k <- if (n_multi_k >= as.integer(shrink_n0)) 1.0 else as.numeric(n_multi_k) / (as.numeric(n_multi_k) + shrink_n0)
      by_tax[[tx]] <- w_k * B_k_hat + (1.0 - w_k) * B_global
    }
  }
  list(B_global = B_global, by_taxon = by_tax)
}

fit_apply_step03_ontogenetic_reaction_norms <- function(closed_leaf_df, specimen_df, sym_names = NULL) {
  if (is.null(specimen_df) || !is.data.frame(specimen_df) || nrow(specimen_df) == 0L ||
      is.null(closed_leaf_df) || !is.data.frame(closed_leaf_df) || nrow(closed_leaf_df) == 0L) {
    return(specimen_df)
  }
  n_spec <- nrow(specimen_df); n_leaf <- nrow(closed_leaf_df)
  norm_pid <- function(d) if ("plant_individual_id" %in% names(d)) { v <- suppressWarnings(as.integer(d$plant_individual_id)); v[is.na(v)] <- 0L; v } else rep(0L, nrow(d))
  l_keys <- paste(trimws(as.character(closed_leaf_df$catalogNumber)), norm_pid(closed_leaf_df), sep = "\r")
  s_keys <- paste(trimws(as.character(specimen_df$catalogNumber)), norm_pid(specimen_df), sep = "\r")
  pull_sp <- function(d) {
    for (cn in c("species_standardized", "scientificName", "taxon")) if (cn %in% names(d)) {
      v <- trimws(as.character(d[[cn]])); v[is.na(v)] <- ""; if (any(nzchar(v))) return(v)
    }
    rep("", nrow(d))
  }
  sp_leaf <- pull_sp(closed_leaf_df); sp_spec <- pull_sp(specimen_df)
  if (!any(nzchar(sp_leaf)) && any(nzchar(sp_spec))) sp_leaf <- sp_spec[match(l_keys, s_keys)]
  sp_leaf[is.na(sp_leaf)] <- ""; sp_spec[is.na(sp_spec)] <- ""

  out_l <- if ("is_contour_outlier" %in% names(closed_leaf_df)) (!is.na(closed_leaf_df$is_contour_outlier) & as.logical(closed_leaf_df$is_contour_outlier)) else rep(FALSE, n_leaf)
  typ_l <- if ("is_type_specimen" %in% names(closed_leaf_df)) (!is.na(closed_leaf_df$is_type_specimen) & as.logical(closed_leaf_df$is_type_specimen)) else rep(FALSE, n_leaf)
  eqc_ok <- if ("efa_qc_pass" %in% names(closed_leaf_df)) !(tolower(trimws(as.character(closed_leaf_df$efa_qc_pass))) %in% c("0", "0.0", "false", "f", "no")) else rep(TRUE, n_leaf)
  keep_l <- eqc_ok & ((!out_l) | typ_l)
  s_dev <- resolve_continuous_shoot_index_r(closed_leaf_df)
  grp_l <- split(seq_len(n_leaf), l_keys)

  if (is.null(sym_names) || length(sym_names) == 0L) sym_names <- grep("^[AD][0-9]+$", names(closed_leaf_df), value = TRUE)
  sym_cols <- intersect(as.character(sym_names), intersect(names(closed_leaf_df), names(specimen_df)))
  sol_l <- if ("solidity" %in% names(closed_leaf_df)) suppressWarnings(as.numeric(closed_leaf_df$solidity)) else rep(0.85, n_leaf)
  ar_l <- if ("aspect_ratio" %in% names(closed_leaf_df)) suppressWarnings(as.numeric(closed_leaf_df$aspect_ratio)) else rep(2.0, n_leaf)
  di_l <- if ("dissection_index" %in% names(closed_leaf_df)) suppressWarnings(as.numeric(closed_leaf_df$dissection_index)) else rep(1.2, n_leaf)
  log_ar_l <- log(pmin(25.0, pmax(0.25, ifelse(is.finite(ar_l) & ar_l > 0, ar_l, 2.0))))
  sol_clean <- ifelse(is.finite(sol_l), pmin(1.0, pmax(0.08, sol_l)), 0.85)
  di_clean <- ifelse(is.finite(di_l), pmax(1.0, di_l), 1.20)

  # Track 1: Closed-contour EFA harmonic track strictly on finite closed contours (zero median imputation of multi-island NAs)
  efa_pc1_l <- rep(NA_real_, n_leaf); H_mat <- NULL; has_harm <- rep(FALSE, n_leaf)
  if (length(sym_cols) >= 1L) {
    H_mat <- as.matrix(closed_leaf_df[, sym_cols, drop = FALSE]); storage.mode(H_mat) <- "double"
    has_harm <- stats::complete.cases(H_mat) & keep_l
    if (sum(has_harm) >= 3L) {
      H_ok <- H_mat[has_harm, , drop = FALSE]; Hc <- sweep(H_ok, 2L, colMeans(H_ok), "-")
      sv_h <- tryCatch(svd(Hc, nu = 0L, nv = 1L), error = function(e) NULL)
      if (!is.null(sv_h) && ncol(sv_h$v) >= 1L) {
        v1 <- as.numeric(sv_h$v[, 1L]); sc1 <- as.numeric(Hc %*% v1)
        if ("A1" %in% sym_cols && stats::sd(sc1) > 1e-10 && stats::sd(H_ok[, "A1"]) > 1e-10) {
          if (isTRUE(suppressWarnings(stats::cor(sc1, -H_ok[, "A1"])) < 0.0)) { v1 <- -v1; sc1 <- -sc1 }
        }
        efa_pc1_l[has_harm] <- sc1
      } else efa_pc1_l[has_harm] <- 0.0
    } else if (any(has_harm)) efa_pc1_l[has_harm] <- 0.0
  }
  n_h_cols <- if (!is.null(H_mat)) ncol(H_mat) else 0L
  Y_harm <- if (n_h_cols >= 1L) cbind(H_mat, efa_pc1 = efa_pc1_l) else NULL

  # Track 2: Parallel ECT_PC1..8 + dimensionless scalar track across all valid leaves (including multi-island dissected leaves)
  ect_cand <- intersect(paste0("ECT_PC", seq_len(8L)), names(closed_leaf_df))
  ect_cols <- ect_cand[vapply(ect_cand, function(cn) sum(is.finite(suppressWarnings(as.numeric(closed_leaf_df[[cn]][keep_l])))) >= 2L, logical(1L))]
  n_ect_cols <- length(ect_cols)
  has_ect1 <- ("ECT_PC1" %in% ect_cols)
  E_mat <- if (n_ect_cols >= 1L) {
    em <- do.call(cbind, lapply(ect_cols, function(cn) suppressWarnings(as.numeric(closed_leaf_df[[cn]])))); colnames(em) <- ect_cols; em
  } else NULL
  has_ect_row <- if (n_ect_cols >= 1L) stats::complete.cases(E_mat) & keep_l else rep(FALSE, n_leaf)
  Y_sc <- cbind(solidity = sol_clean, log_ar = log_ar_l, di = di_clean)

  det_l <- if ("determiner_tier" %in% names(closed_leaf_df)) tolower(trimws(as.character(closed_leaf_df$determiner_tier))) else rep("", n_leaf)
  non_brz <- eqc_ok & (!out_l) & (det_l != "tier_3_bronze")
  fit_m <- if (sum(non_brz) >= 6L) non_brz else keep_l
  if (sum(fit_m) < 3L) fit_m <- if (sum(eqc_ok) >= 3L) eqc_ok else rep(TRUE, n_leaf)

  phi2_all <- 4.0 * s_dev * (1.0 - s_dev)
  Z_all <- cbind(1.0, s_dev, phi2_all)
  u_lk <- unique(l_keys); m_lk <- match(l_keys, u_lk)
  sw_all <- 1.0 / sqrt(pmax(1.0, as.numeric(tabulate(m_lk, nbins = length(u_lk))[m_lk])))

  pop_sc <- .fit_taxon_stratified_b_pop_s03(Z_all, Y_sc, s_dev, fit_m, sp_leaf, grp_l, sw_all, shrink_n0 = 15.0)
  pop_h <- if (n_h_cols >= 1L && sum(fit_m & has_harm) >= 3L) .fit_taxon_stratified_b_pop_s03(Z_all, Y_harm, s_dev, fit_m & has_harm, sp_leaf, grp_l, sw_all, shrink_n0 = 15.0) else NULL
  pop_e <- if (n_ect_cols >= 1L && sum(fit_m & has_ect_row) >= 3L) .fit_taxon_stratified_b_pop_s03(Z_all, E_mat, s_dev, fit_m & has_ect_row, sp_leaf, grp_l, sw_all, shrink_n0 = 15.0) else NULL
  get_b <- function(pop_obj, tx) if (is.null(pop_obj)) NULL else if (nzchar(tx) && !is.null(pop_obj$by_taxon[[tx]])) pop_obj$by_taxon[[tx]] else pop_obj$B_global

  # Empirical-variance (MoM/REML) shrinkage ratios Lambda = diag(lam0, lam1, lam2) from multi-leaf shoots
  lam0 <- 0.55; lam1 <- 1.50; lam2 <- 3.50
  sc_sd <- apply(Y_sc[fit_m, c(1L, 2L), drop = FALSE], 2L, stats::sd, na.rm = TRUE)
  sc_sd[!is.finite(sc_sd) | sc_sd < 1e-6] <- 1.0
  b_ols_l <- list(); sig2_v <- numeric(0); inv_diag_l <- list()
  for (g_i in grp_l) {
    gi <- g_i[keep_l[g_i]]; if (length(gi) < 3L) next
    sp_g <- max(s_dev[gi], na.rm = TRUE) - min(s_dev[gi], na.rm = TRUE); if (!is.finite(sp_g) || sp_g < 0.30) next
    B_sc_g <- get_b(pop_sc, sp_leaf[gi[1L]])
    Zg <- Z_all[gi, , drop = FALSE]
    Rg <- sweep((Y_sc[gi, c(1L, 2L), drop = FALSE] - Zg %*% B_sc_g[, c(1L, 2L), drop = FALSE]), 2L, sc_sd, "/")
    XtX_i <- tryCatch(solve(crossprod(Zg) + diag(c(1e-4, 1e-3, 1e-2))), error = function(e) NULL)
    if (is.null(XtX_i)) next
    bg <- XtX_i %*% crossprod(Zg, Rg); eg <- Rg - Zg %*% bg
    sig2_v <- c(sig2_v, mean(colSums(eg^2)) / max(1L, nrow(Zg) - 3L))
    b_ols_l[[length(b_ols_l) + 1L]] <- bg; inv_diag_l[[length(inv_diag_l) + 1L]] <- diag(XtX_i)
  }
  if (length(b_ols_l) >= 12L) {
    sig2_hat <- max(1e-4, stats::median(sig2_v, na.rm = TRUE))
    inv_m <- rowMeans(do.call(cbind, inv_diag_l), na.rm = TRUE)
    est_lam <- function(row_j, lo, hi, fb) {
      m_j <- do.call(rbind, lapply(b_ols_l, function(b) as.numeric(b[row_j, ])))
      tau2 <- mean(apply(m_j, 2L, stats::var, na.rm = TRUE), na.rm = TRUE) - sig2_hat * inv_m[row_j]
      if (is.finite(tau2) && tau2 > 1e-4) pmin(hi, pmax(lo, sig2_hat / tau2)) else fb
    }
    lam0 <- est_lam(1L, 0.25, 4.00, 0.55); lam1 <- est_lam(2L, 0.35, 6.00, 1.50); lam2 <- est_lam(3L, 0.75, 10.00, 3.50)
  }
  Lambda <- diag(c(lam0, lam1, lam2))
  lz_l <- if ("leaf_zone" %in% names(closed_leaf_df)) tolower(trimws(as.character(closed_leaf_df$leaf_zone))) else rep("basal", n_leaf)
  H_spec <- if (n_h_cols >= 1L) { m <- as.matrix(specimen_df[, sym_cols, drop = FALSE]); storage.mode(m) <- "double"; m } else NULL
  ect_spec_cols <- intersect(ect_cols, names(specimen_df))
  E_spec <- if (length(ect_spec_cols) >= 1L) { m <- as.matrix(specimen_df[, ect_spec_cols, drop = FALSE]); storage.mode(m) <- "double"; m } else NULL
  has_sol_c <- "solidity" %in% names(specimen_df); sol_sp <- if (has_sol_c) as.numeric(specimen_df$solidity) else NULL
  has_ar_c <- "aspect_ratio" %in% names(specimen_df); ar_sp <- if (has_ar_c) as.numeric(specimen_df$aspect_ratio) else NULL
  has_di_c <- "dissection_index" %in% names(specimen_df); di_sp <- if (has_di_c) as.numeric(specimen_df$dissection_index) else NULL
  has_mts_c <- "morph_tier_source" %in% names(specimen_df); mts_sp <- if (has_mts_c) as.character(specimen_df$morph_tier_source) else NULL

  blup_chunk_fn <- function(s_idx) {
    ms <- length(s_idx)
    smin_v <- sspan_v <- r2_v <- efas_v <- ects_v <- sols_v <- ars_v <- midc_v <- rep(NA_real_, ms)
    H_sub <- if (!is.null(H_spec)) H_spec[s_idx, , drop = FALSE] else NULL
    E_sub <- if (!is.null(E_spec)) E_spec[s_idx, , drop = FALSE] else NULL
    sol_u <- if (has_sol_c) sol_sp[s_idx] else NULL; ar_u <- if (has_ar_c) ar_sp[s_idx] else NULL
    di_u <- if (has_di_c) di_sp[s_idx] else NULL; mts_u <- if (has_mts_c) mts_sp[s_idx] else NULL

    for (k in seq_len(ms)) {
      i <- s_idx[k]; idx_raw <- grp_l[[s_keys[i]]]
      if (is.null(idx_raw) || length(idx_raw) == 0L) next
      idx <- idx_raw[keep_l[idx_raw]]; if (length(idx) == 0L) idx <- idx_raw[eqc_ok[idx_raw]]
      if (length(idx) == 0L) next
      tx_i <- if (nzchar(sp_spec[i])) sp_spec[i] else sp_leaf[idx[1L]]

      si <- s_dev[idx]; s_min_i <- min(si, na.rm = TRUE); s_span_i <- max(si, na.rm = TRUE) - s_min_i
      Zi <- Z_all[idx, , drop = FALSE]; B_sc_i <- get_b(pop_sc, tx_i)
      Vi_sc <- solve(crossprod(Zi) + Lambda)
      Ui_sc <- Vi_sc %*% crossprod(Zi, Y_sc[idx, , drop = FALSE] - Zi %*% B_sc_i)
      a_sc <- as.numeric(B_sc_i[1L, ] + Ui_sc[1L, ]); b_sc <- as.numeric(B_sc_i[2L, ] + Ui_sc[2L, ]); g_sc <- as.numeric(B_sc_i[3L, ] + Ui_sc[3L, ])

      idx_h <- idx[has_harm[idx]]; a_h <- b_h <- g_h <- NULL
      if (!is.null(pop_h) && length(idx_h) >= 1L) {
        Zh <- Z_all[idx_h, , drop = FALSE]; B_h_i <- get_b(pop_h, tx_i)
        Uh <- solve(crossprod(Zh) + Lambda) %*% crossprod(Zh, Y_harm[idx_h, , drop = FALSE] - Zh %*% B_h_i)
        a_h <- as.numeric(B_h_i[1L, ] + Uh[1L, ]); b_h <- as.numeric(B_h_i[2L, ] + Uh[2L, ]); g_h <- as.numeric(B_h_i[3L, ] + Uh[3L, ])
      }
      idx_e <- idx[has_ect_row[idx]]; a_e <- b_e <- g_e <- NULL
      if (!is.null(pop_e) && length(idx_e) >= 1L) {
        Ze <- Z_all[idx_e, , drop = FALSE]; B_e_i <- get_b(pop_e, tx_i)
        Ue <- solve(crossprod(Ze) + Lambda) %*% crossprod(Ze, E_mat[idx_e, , drop = FALSE] - Ze %*% B_e_i)
        a_e <- as.numeric(B_e_i[1L, ] + Ue[1L, ]); b_e <- as.numeric(B_e_i[2L, ] + Ue[2L, ]); g_e <- as.numeric(B_e_i[3L, ] + Ue[3L, ])
      }

      has_span_i <- (length(idx) >= 3L) && is.finite(s_span_i) && (s_span_i >= 0.30)
      smin_v[k] <- round(s_min_i, 4); sspan_v[k] <- round(s_span_i, 4)
      if (isTRUE(has_span_i)) {
        Y_sc_i <- sweep(Y_sc[idx, c(1L, 2L), drop = FALSE], 2L, sc_sd, "/")
        Y_hat_i <- sweep(Zi %*% (B_sc_i[, c(1L, 2L), drop = FALSE] + Ui_sc[, c(1L, 2L), drop = FALSE]), 2L, sc_sd, "/")
        if (!is.null(b_h) && length(idx_h) == length(idx)) {
          sd_ef <- max(stats::sd(Y_harm[fit_m & has_harm, n_h_cols + 1L], na.rm = TRUE), 1e-6)
          Y_sc_i <- cbind(Y_harm[idx_h, n_h_cols + 1L] / sd_ef, Y_sc_i)
          Y_hat_i <- cbind(as.numeric(Z_all[idx_h, , drop = FALSE] %*% c(a_h[n_h_cols + 1L], b_h[n_h_cols + 1L], g_h[n_h_cols + 1L])) / sd_ef, Y_hat_i)
        } else if (!is.null(b_e) && has_ect1 && length(idx_e) == length(idx)) {
          e1_pos <- match("ECT_PC1", ect_cols); sd_e1 <- max(stats::sd(E_mat[fit_m & has_ect_row, e1_pos], na.rm = TRUE), 1e-6)
          Y_sc_i <- cbind(E_mat[idx_e, e1_pos] / sd_e1, Y_sc_i)
          Y_hat_i <- cbind(as.numeric(Z_all[idx_e, , drop = FALSE] %*% c(a_e[e1_pos], b_e[e1_pos], g_e[e1_pos])) / sd_e1, Y_hat_i)
        }
        sst_i <- sum(sweep(Y_sc_i, 2L, colMeans(Y_sc_i), "-")^2); sse_i <- sum((Y_sc_i - Y_hat_i)^2)
        r2_v[k] <- if (is.finite(sst_i) && sst_i > 1e-8 && is.finite(sse_i)) round(max(0.0, min(1.0, 1.0 - sse_i / sst_i)), 5) else NA_real_
        if (!is.null(b_h) && length(idx_h) >= 2L) efas_v[k] <- round(b_h[n_h_cols + 1L], 5)
        if (!is.null(b_e) && has_ect1 && length(idx_e) >= 2L) ects_v[k] <- round(b_e[match("ECT_PC1", ect_cols)], 5)
        sols_v[k] <- round(b_sc[1L], 5); ars_v[k] <- round(b_sc[2L], 5); midc_v[k] <- round(g_sc[1L], 5)
      }

      if (isTRUE(has_span_i) && is.finite(s_min_i) && s_min_i > 0.35 && s_min_i <= 0.65) {
        rec_geom <- NULL
        if (!is.null(a_h) && !is.null(H_sub) && length(idx_h) >= 2L) {
          h_pred <- round(a_h[seq_len(n_h_cols)], 6)
          H_sub[k, ] <- h_pred
          rec_geom <- .reconstruct_basal_contour_scalars_s03(h_pred, sym_cols)
        }
        if (!is.null(rec_geom)) {
          if (has_sol_c) sol_u[k] <- round(rec_geom$solidity, 4)
          if (has_ar_c) ar_u[k] <- round(rec_geom$aspect_ratio, 4)
          if (has_di_c) di_u[k] <- round(rec_geom$dissection_index, 4)
        } else {
          if (has_sol_c) sol_u[k] <- round(min(1.0, max(0.10, a_sc[1L])), 4)
          if (has_ar_c) ar_u[k] <- round(min(25.0, max(0.35, exp(a_sc[2L]))), 4)
          if (has_di_c) di_u[k] <- round(max(1.0, a_sc[3L]), 4)
        }
        if (!is.null(a_e) && !is.null(E_sub) && length(idx_e) >= 2L) {
          E_sub[k, ] <- round(a_e[match(ect_spec_cols, ect_cols)], 6)
        }
      } else if (length(idx) >= 2L && any(si > 0.35 & si <= 0.65) && any(si <= 0.35)) {
        if (!is.null(b_h) && !is.null(H_sub) && length(idx_h) >= 2L && any(s_dev[idx_h] <= 0.35)) {
          sh <- s_dev[idx_h]; s_ref <- stats::median(sh[sh <= 0.35]); phi_ref <- 4.0 * s_ref * (1.0 - s_ref)
          w0 <- exp(-((pmax(0.0, sh - s_ref) / 0.36)^4)); w0[sh > 0.65] <- 0.0
          if (sum(w0) > 1e-8) {
            w0 <- w0 / sum(w0); ds <- sh - s_ref; dphi <- phi2_all[idx_h] - phi_ref
            Y_tr_h <- Y_harm[idx_h, seq_len(n_h_cols), drop = FALSE] - tcrossprod(ds, b_h[seq_len(n_h_cols)]) - tcrossprod(dphi, g_h[seq_len(n_h_cols)])
            H_sub[k, ] <- round(as.numeric(crossprod(w0, Y_tr_h)), 6)
          }
        }
      }
      all_caul_i <- all(!is.na(lz_l[idx]) & lz_l[idx] == "cauline")
      if (has_mts_c) mts_u[k] <- if (isTRUE(all_caul_i) || (is.finite(s_min_i) && s_min_i > 0.65)) "Cauline_Only_Fallback" else "Basal_Rosette"
    }
    list(smin = smin_v, sspan = sspan_v, r2 = r2_v, efas = efas_v, ects = ects_v, sols = sols_v,
         ars = ars_v, midc = midc_v, H = H_sub, E = E_sub, sol = sol_u, ar = ar_u, di = di_u, mts = mts_u)
  }

  n_w <- if (n_spec >= 96L && exists("resolve_packera_workers", mode = "function")) resolve_packera_workers(64L, ceiling(n_spec / 64L)) else 1L
  if (n_w > 1L && exists("packera_mclapply", mode = "function")) {
    ch_l <- packera_mclapply(parallel::splitIndices(n_spec, min(n_spec, n_w)), blup_chunk_fn, mc.cores = n_w)
    uv <- function(nm) unlist(lapply(ch_l, `[[`, nm), use.names = FALSE)
    res_b <- list(smin = uv("smin"), sspan = uv("sspan"), r2 = uv("r2"), efas = uv("efas"), ects = uv("ects"),
      sols = uv("sols"), ars = uv("ars"), midc = uv("midc"),
      H = if (!is.null(H_spec)) do.call(rbind, lapply(ch_l, `[[`, "H")) else NULL,
      E = if (!is.null(E_spec)) do.call(rbind, lapply(ch_l, `[[`, "E")) else NULL,
      sol = if (has_sol_c) uv("sol") else NULL, ar = if (has_ar_c) uv("ar") else NULL,
      di = if (has_di_c) uv("di") else NULL, mts = if (has_mts_c) uv("mts") else NULL)
  } else {
    res_b <- blup_chunk_fn(seq_len(n_spec))
  }

  specimen_df$ontogeny_s_min <- res_b$smin; specimen_df$ontogeny_s_span <- res_b$sspan
  specimen_df$ontogeny_blup_r2 <- res_b$r2; specimen_df$ontogeny_efa_slope_pc1 <- res_b$efas
  specimen_df$ontogeny_ect_slope_pc1 <- res_b$ects; specimen_df$ontogeny_solidity_slope <- res_b$sols
  specimen_df$ontogeny_ar_slope <- res_b$ars; specimen_df$ontogeny_mid_curvature <- res_b$midc
  if (!is.null(H_spec) && !is.null(res_b$H)) specimen_df[, sym_cols] <- res_b$H
  if (!is.null(E_spec) && !is.null(res_b$E)) specimen_df[, ect_spec_cols] <- res_b$E
  if (has_sol_c) specimen_df$solidity <- res_b$sol
  if (has_ar_c) specimen_df$aspect_ratio <- res_b$ar
  if (has_di_c) specimen_df$dissection_index <- res_b$di
  if (has_mts_c) specimen_df$morph_tier_source <- res_b$mts
  specimen_df
}

fit_ontogenetic_reaction_norm_blups <- fit_apply_step03_ontogenetic_reaction_norms
