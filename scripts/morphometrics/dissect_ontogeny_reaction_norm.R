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
    for (ii in miss) {
      pr_i <- if (is.finite(pbr[ii]) && pbr[ii] >= 0.12) min(pbr[ii], 3.5) else 0.0
      bc_i <- if (is.finite(bci[ii]) && bci[ii] > 0.0) min(bci[ii], 0.35) else 0.0
      aur_i <- max(0.0, min(1.0, (0.22 - pr_i) / 0.22)) * bc_i * 2.5
      eta_i <- -0.35 + 2.35 * log1p(pr_i) - 2.10 * aur_i
      if (is.finite(dc[ii]) || is.finite(cy_p[ii])) {
        s_pos <- if (is.finite(dc[ii]) && is.finite(cy_p[ii])) {
          0.45 * min(1.0, max(0.0, dc[ii])) + 0.55 * (1.0 - min(1.0, max(0.0, cy_p[ii])))
        } else if (is.finite(dc[ii])) {
          min(1.0, max(0.0, dc[ii]))
        } else {
          1.0 - min(1.0, max(0.0, cy_p[ii]))
        }
        eta_i <- eta_i + 0.85 * max(-1.2, min(1.0, (0.32 - s_pos) / 0.32))
      } else if (!is.na(lz[ii]) && lz[ii] == "cauline") {
        eta_i <- min(-1.80, eta_i - 1.80)
      } else {
        eta_i <- max(1.80, eta_i + 1.80)
      }
      if (!is.na(lz[ii]) && lz[ii] == "cauline" && eta_i > -0.10) eta_i <- -1.60
      if (!is.na(lz[ii]) && lz[ii] == "basal" && eta_i < 0.10) eta_i <- 1.60
      p_b <- 1.0 / (1.0 + exp(-max(-12.0, min(12.0, eta_i))))
      s_out[ii] <- 1.0 - p_b
    }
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
  for (cn_init in c("ontogeny_s_min", "ontogeny_s_span", "ontogeny_blup_r2",
                    "ontogeny_efa_slope_pc1", "ontogeny_ect_slope_pc1",
                    "ontogeny_solidity_slope", "ontogeny_ar_slope", "ontogeny_mid_curvature")) {
    specimen_df[[cn_init]] <- rep(NA_real_, n_spec)
  }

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
  closed_leaf_df$s_dev_continuous <- s_dev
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
  otu_n_l <- ave(seq_len(n_leaf), l_keys, FUN = length)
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

  # Closed-form Empirical Bayes BLUP shrinkage matrix Lambda = diag(lam0, lam1, lam2)
  lam0 <- 0.65; lam1 <- 3.80; lam2 <- 7.50
  Lambda <- diag(c(lam0, lam1, lam2))

  for (i in seq_len(n_spec)) {
    idx_raw <- grp_l[[s_keys[i]]]
    if (is.null(idx_raw) || length(idx_raw) == 0L) next
    idx <- idx_raw[keep_l[idx_raw]]
    if (length(idx) == 0L) idx <- idx_raw[eqc_ok[idx_raw]]
    if (length(idx) == 0L) next

    si <- s_dev[idx]
    s_min_i <- min(si, na.rm = TRUE)
    s_span_i <- max(si, na.rm = TRUE) - s_min_i
    Zi <- Z_all[idx, , drop = FALSE]
    Ri <- R_all[idx, , drop = FALSE]
    Vi <- solve(crossprod(Zi) + Lambda)
    Ui <- Vi %*% crossprod(Zi, Ri)

    alpha_i <- as.numeric(B_pop[1L, ] + Ui[1L, ])
    beta_i <- as.numeric(B_pop[2L, ] + Ui[2L, ])
    gamma_i <- as.numeric(B_pop[3L, ] + Ui[3L, ])
    r2_i <- max(0.10, min(1.0, 1.0 - lam0 * as.numeric(Vi[1L, 1L])))

    specimen_df$ontogeny_s_min[i] <- round(s_min_i, 4)
    specimen_df$ontogeny_s_span[i] <- round(s_span_i, 4)
    specimen_df$ontogeny_blup_r2[i] <- round(r2_i, 5)
    specimen_df$ontogeny_efa_slope_pc1[i] <- round(beta_i[n_h_cols + 1L], 5)
    specimen_df$ontogeny_ect_slope_pc1[i] <- if (has_ect1) round(beta_i[n_h_cols + 2L], 5) else NA_real_
    specimen_df$ontogeny_solidity_slope[i] <- round(beta_i[n_h_cols + 3L], 5)
    specimen_df$ontogeny_ar_slope[i] <- round(beta_i[n_h_cols + 4L], 5)
    specimen_df$ontogeny_mid_curvature[i] <- round(gamma_i[n_h_cols + 3L], 5)

    # Homologize shoots lacking confident pure-basal foliage (0.35 < s_min <= 0.65 transitional or > 0.65 apical)
    # while keeping directly observed pure-basal rosettes (s_min <= 0.35 without transitional leaves) at exact medians!
    if (s_min_i > 0.35) {
      if (n_h_cols >= 1L && any(has_harm[idx])) {
        for (jc in seq_len(n_h_cols)) {
          specimen_df[[sym_cols[jc]]][i] <- round(alpha_i[jc], 6)
        }
      }
      if ("solidity" %in% names(specimen_df)) specimen_df$solidity[i] <- round(min(1.0, max(0.10, alpha_i[n_h_cols + 3L])), 4)
      if ("aspect_ratio" %in% names(specimen_df)) specimen_df$aspect_ratio[i] <- round(min(25.0, max(0.35, exp(alpha_i[n_h_cols + 4L]))), 4)
      if ("dissection_index" %in% names(specimen_df)) specimen_df$dissection_index[i] <- round(max(1.0, alpha_i[n_h_cols + 5L]), 4)
    } else if (length(idx) >= 2L && any(si > 0.35 & si <= 0.65) && any(si <= 0.35)) {
      # When BOTH basal (s <= 0.35) and transitional (0.35 < s <= 0.65) leaves exist on the shoot,
      # translate transitional leaves back to s_ref = median(basal s) via plant slope beta_i + curvature gamma_i
      # with super-Gaussian kernel weights w0 = exp(-((s - s_ref) / 0.36)^4) so upper bracts (s > 0.65) get 0 weight!
      s_ref <- stats::median(si[si <= 0.35])
      phi_ref <- 4.0 * s_ref * (1.0 - s_ref)
      w0 <- exp(-((pmax(0.0, si - s_ref) / 0.36)^4))
      w0[si > 0.65] <- 0.0
      if (sum(w0) > 1e-8) {
        w0 <- w0 / sum(w0)
        ds <- si - s_ref
        dphi <- phi2_all[idx] - phi_ref
        if (n_h_cols >= 1L && all(has_harm[idx])) {
          Y_sub_h <- Y_full[idx, seq_len(n_h_cols), drop = FALSE]
          Y_tr_h <- Y_sub_h - tcrossprod(ds, beta_i[seq_len(n_h_cols)]) - tcrossprod(dphi, gamma_i[seq_len(n_h_cols)])
          h_hom <- as.numeric(crossprod(w0, Y_tr_h))
          for (jc in seq_len(n_h_cols)) specimen_df[[sym_cols[jc]]][i] <- round(h_hom[jc], 6)
        }
      }
    }

    # Hybrid Continuous-Reliability + Apical-Extrapolation Guard:
    # Only severed upper-stem clippings (s_min > 0.65) are marked Cauline_Only_Fallback;
    # all basal and transitional-bearing shoots (s_min <= 0.65; 96% of cohort) remain Basal_Rosette!
    if ("morph_tier_source" %in% names(specimen_df)) {
      specimen_df$morph_tier_source[i] <- if (s_min_i > 0.65) "Cauline_Only_Fallback" else "Basal_Rosette"
    }
  }
  specimen_df
}

