if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/morphometrics/gmm_cda/step04_audit_zscore_ramet_utils.R
# Non-destructive within-taxon allometry audit residuals, Wilson-Hilferty chi-sq
# z-score normalization across heterogeneous subspace degrees of freedom, and
# 95% morphospace multi-ramet herbarium sheet consistency enforcement.
# Pure POSIX ERE compliant.
# ==============================================================================

chisq_wilson_hilferty_z_r <- function(d2_vec, df_vec) {
  n <- length(d2_vec)
  if (n == 0L) return(numeric(0))
  d2 <- suppressWarnings(as.numeric(d2_vec))
  nu <- pmax(1.0, suppressWarnings(as.numeric(rep_len(df_vec, n))))
  out <- rep(NA_real_, n)
  ok <- is.finite(d2) & (d2 >= 0.0) & is.finite(nu)
  if (!any(ok)) return(out)
  v_k <- 2.0 / (9.0 * nu[ok])
  out[ok] <- ((pmax(d2[ok], 0.0) / nu[ok])^(1.0 / 3.0) - (1.0 - v_k)) / sqrt(v_k)
  out
}

.compute_step04_allometry_anova_r <- function(Y, gold_df, permutations = 999L) {
  anova_df <- NULL; pw_df <- NULL
  if (identical(tolower(trimws(Sys.getenv("PLANTMATICS_STAT_MODE", unset = "publication_exact"))), "exploratory_fast")) {
    permutations <- min(as.integer(permutations), 199L)
  }
  rr_par <- if (nrow(gold_df) >= 96L && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(64L, ceiling(permutations / 25L)) else FALSE
  if (is.numeric(rr_par) && rr_par <= 1L) rr_par <- FALSE
  if (requireNamespace("RRPP", quietly = TRUE) && nlevels(gold_df$scientificName) >= 2L) {
    fit_rrpp <- .run_lm_rrpp_pinned(Y, gold_df$log_centsize, gold_df$scientificName, gold_df$eff_weight, permutations, rr_par)
    if (!is.null(fit_rrpp)) {
      anova_df <- as.data.frame(anova(fit_rrpp)$table); anova_df$Term <- rownames(anova_df); rownames(anova_df) <- NULL
      if ("SS" %in% names(anova_df)) anova_df$SumOfSqs <- anova_df$SS; if ("Rsq" %in% names(anova_df)) anova_df$R2 <- anova_df$Rsq; if ("Pr(>F)" %in% names(anova_df)) anova_df$p_value <- anova_df[["Pr(>F)"]]
      pw_df <- if (exists(".run_rrpp_pairwise_and_disparity", mode = "function")) .run_rrpp_pairwise_and_disparity(fit_rrpp, Y, gold_df$log_centsize, gold_df$scientificName, permutations, rr_par) else NULL
    }
  }
  if (is.null(anova_df) && requireNamespace("vegan", quietly = TRUE) && nlevels(gold_df$scientificName) >= 2L) {
    ad_par <- if (is.numeric(rr_par) && rr_par > 1L) as.integer(rr_par) else 1L
    af <- local({
      keys <- c("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "RCPP_PARALLEL_NUM_THREADS")
      old_e <- Sys.getenv(keys, unset = NA_character_)
      on.exit(for (nm in keys) if (is.na(old_e[[nm]])) Sys.unsetenv(nm) else do.call(Sys.setenv, stats::setNames(list(old_e[[nm]]), nm)), add = TRUE)
      Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1", RCPP_PARALLEL_NUM_THREADS = "1")
      tryCatch(vegan::adonis2(Y ~ log_centsize * scientificName, data = gold_df, permutations = permutations, method = "euclidean", by = "terms", parallel = ad_par), error = function(e) NULL)
    })
    if (!is.null(af)) { anova_df <- as.data.frame(af); anova_df$Term <- rownames(anova_df); rownames(anova_df) <- NULL; if ("F.Model" %in% names(anova_df)) anova_df$F <- anova_df$F.Model; if ("Pr(>F)" %in% names(anova_df)) anova_df$p_value <- anova_df[["Pr(>F)"]] }
  }
  if (is.null(anova_df)) {
    # Fast weighted QR hat-matrix projection (mathematically identical to sequential stats::lm fits)
    Yc <- scale(Y, center = TRUE, scale = FALSE); SSt <- sum(Yc^2); No <- nrow(gold_df)
    sw <- sqrt(pmax(as.numeric(gold_df$eff_weight), 1e-12))
    qr_fit_ss <- function(X_des) {
      q_obj <- qr(X_des * sw); rk <- q_obj$rank
      if (rk < 1L) return(list(ss = 0.0, rank = 0L))
      Q_m <- qr.Q(q_obj)[, seq_len(rk), drop = FALSE]
      fitted_mat <- (Q_m %*% crossprod(Q_m, Yc * sw)) / sw
      list(ss = sum(fitted_mat^2), rank = rk)
    }
    r1 <- qr_fit_ss(stats::model.matrix(~ log_centsize, data = gold_df)); SSz <- r1$ss; dz <- r1$rank - 1L
    if (nlevels(gold_df$scientificName) >= 2L) {
      r2 <- qr_fit_ss(stats::model.matrix(~ log_centsize + scientificName, data = gold_df)); S12 <- r2$ss; SStx <- S12 - SSz; dtx <- r2$rank - r1$rank
      r3 <- qr_fit_ss(stats::model.matrix(~ log_centsize * scientificName, data = gold_df)); S123 <- r3$ss; SSi <- S123 - S12; di <- r3$rank - r2$rank
      SSr <- SSt - S123; dr <- No - r3$rank; MSr <- SSr / max(dr, 1L); Fz <- (SSz / max(dz, 1L)) / MSr; Ftx <- (SStx / max(dtx, 1L)) / MSr; Fi <- (SSi / max(di, 1L)) / MSr
      ptx <- round(stats::pf(Ftx, dtx, dr, lower.tail = FALSE), 5); pi <- round(stats::pf(Fi, di, dr, lower.tail = FALSE), 5)
    } else {
      SStx <- 0.0; dtx <- 0L; SSi <- 0.0; di <- 0L; SSr <- SSt - SSz; dr <- No - r1$rank; MSr <- SSr / max(dr, 1L)
      Fz <- (SSz / max(dz, 1L)) / MSr; Ftx <- NA_real_; Fi <- NA_real_; ptx <- NA_real_; pi <- NA_real_
    }
    anova_df <- data.frame(Term = c("log_centsize", "scientificName", "log_centsize:scientificName", "Residual", "Total"), Df = c(dz, dtx, di, dr, No - 1L), SumOfSqs = round(c(SSz, SStx, SSi, SSr, SSt), 4), R2 = round(c(SSz / SSt, SStx / SSt, SSi / SSt, SSr / SSt, 1.0), 6), F = c(round(Fz, 4), round(Ftx, 4), round(Fi, 4), NA_real_, NA_real_), p_value = c(round(stats::pf(Fz, dz, dr, lower.tail = FALSE), 5), ptx, pi, NA_real_, NA_real_), stringsAsFactors = FALSE)
  }
  list(anova_df = anova_df, pw_df = pw_df)
}

store_step04_within_taxon_allometry_residuals <- function(
  morpho_df, sub_df, gold_df, valid_idx, sym_names, active_cols,
  beta_within, pca_resids, eff_weight, should_correct, output_report = ""
) {
  if (!is.null(output_report) && nzchar(output_report)) {
    homog_csv <- file.path(dirname(output_report), "allometry_homogeneity_test.csv")
    if (!identical(normalizePath(homog_csv, mustWork = FALSE), normalizePath(output_report, mustWork = FALSE)) && file.exists(output_report)) {
      tryCatch(file.copy(output_report, homog_csv, overwrite = TRUE), error = function(e) NULL)
    }
  }
  if (length(valid_idx) == 0L || is.null(pca_resids)) return(morpho_df)

  # Compute taxon-specific weighted mean log_centsize so between-species evolutionary stature is NEVER erased
  g_sp <- as.character(gold_df$scientificName)
  s_sp <- as.character(sub_df$scientificName)
  grand_cs <- stats::weighted.mean(gold_df$log_centsize, w = eff_weight, na.rm = TRUE)
  sp_cs_map <- vapply(split(seq_len(nrow(gold_df)), g_sp), function(ii) {
    stats::weighted.mean(gold_df$log_centsize[ii], w = eff_weight[ii], na.rm = TRUE)
  }, numeric(1L))
  ref_cs_sub <- ifelse(s_sp %in% names(sp_cs_map), unname(sp_cs_map[s_sp]), grand_cs)
  delta_cs <- sub_df$log_centsize - ref_cs_sub

  Y_sub <- as.matrix(sub_df[, sym_names, drop = FALSE])
  Y_wt_adj <- Y_sub - outer(delta_cs, beta_within)
  X_wt_c <- sweep(Y_wt_adj[, active_cols, drop = FALSE], 2L, pca_resids$center, "-")
  pcs_wt <- X_wt_c %*% pca_resids$rotation
  k_keep <- min(5L, ncol(pcs_wt))
  for (j in seq_len(k_keep)) {
    col_r <- paste0("allom_resid_PC", j)
    morpho_df[[col_r]] <- rep(NA_real_, nrow(morpho_df))
    morpho_df[[col_r]][valid_idx] <- round(as.numeric(pcs_wt[, j]), 6)
  }

  if (isTRUE(should_correct)) {
    sc_cands <- intersect(c("ECT_PC1", "ECT_PC2", "solidity", "dissection_index", "aspect_ratio", "basal_cordate_index"), names(morpho_df))
    for (sc_nm in sc_cands) {
      yv_g <- suppressWarnings(as.numeric(gold_df[[sc_nm]]))
      ok_g <- is.finite(yv_g) & is.finite(gold_df$log_centsize)
      if (sum(ok_g) < 10L || stats::sd(yv_g[ok_g]) <= 1e-6) next
      g_sub <- gold_df[ok_g, , drop = FALSE]; g_sub$.y_sc <- yv_g[ok_g]; g_sub$scientificName <- droplevels(factor(g_sub$scientificName))
      fs <- tryCatch(if (nlevels(g_sub$scientificName) >= 2L) stats::lm(.y_sc ~ log_centsize + scientificName, data = g_sub, weights = eff_weight) else stats::lm(.y_sc ~ log_centsize, data = g_sub, weights = eff_weight), error = function(e) NULL)
      if (!is.null(fs)) {
        b_sc <- unname(stats::coef(fs)["log_centsize"])
        if (is.finite(b_sc)) {
          yv_s <- suppressWarnings(as.numeric(morpho_df[[sc_nm]][valid_idx]))
          fv <- is.finite(yv_s)
          rc_nm <- paste0("allom_resid_", sc_nm)
          morpho_df[[rc_nm]] <- rep(NA_real_, nrow(morpho_df))
          if (any(fv)) morpho_df[[rc_nm]][valid_idx[fv]] <- round(yv_s[fv] - b_sc * delta_cs[fv], 6)
        }
      }
    }
    attr(morpho_df, "allometry_audit_residuals_populated") <- TRUE
  }
  morpho_df
}

enforce_multiramet_sheet_consistency_r <- function(df, cda_res, gmm_res = NULL) {
  n <- if (is.null(df) || !is.data.frame(df)) 0L else nrow(df)
  if (n < 2L || !all(c("catalogNumber", "plant_individual_id") %in% names(df))) return(df)
  cats <- trimws(as.character(df$catalogNumber))
  pids <- suppressWarnings(as.integer(df$plant_individual_id)); pids[is.na(pids)] <- 0L
  dup_cats <- unique(cats[!is.na(cats) & nzchar(cats) & duplicated(cats)])
  if (length(dup_cats) == 0L) return(df)

  Xp <- if (!is.null(cda_res) && is.matrix(cda_res$X_proj) && nrow(cda_res$X_proj) == n) cda_res$X_proj else NULL
  Sr <- if (!is.null(cda_res) && is.matrix(cda_res$S_reg)) cda_res$S_reg else NULL
  sh <- if (!is.null(cda_res) && is.list(cda_res$shared_subspace)) cda_res$shared_subspace else NULL
  if (is.null(Xp) && is.null(sh)) return(df)
  S_inv <- if (!is.null(Xp) && !is.null(Sr) && nrow(Sr) == ncol(Xp)) {
    tryCatch(solve(Sr), error = function(e) diag(1.0 / pmax(diag(Sr), 1e-5), ncol(Xp)))
  } else NULL

  is_typ <- if ("is_type_specimen" %in% names(df)) (!is.na(df$is_type_specimen) & as.logical(df$is_type_specimen)) else rep(FALSE, n)
  is_act <- if ("is_passive" %in% names(df)) !as.logical(df$is_passive) else rep(FALSE, n)
  aw <- if ("authority_weight" %in% names(df)) suppressWarnings(as.numeric(df$authority_weight)) else rep(1.0, n)
  aw[!is.finite(aw) | aw < 0.0] <- 0.0
  pp <- if ("cda_posterior_prob" %in% names(df)) suppressWarnings(as.numeric(df$cda_posterior_prob)) else rep(0.5, n)
  pp[!is.finite(pp)] <- 0.5
  rel_score <- ifelse(is_typ, 100.0, 0.0) + ifelse(is_act, 10.0, 0.0) + (aw + 0.25) * pp

  sp_act <- if ("species_standardized" %in% names(df)) as.character(df$species_standardized[is_act]) else character(0)
  n_grp_act <- max(1L, length(unique(sp_act[!is.na(sp_act) & nzchar(sp_act)])))
  ne_sr_raw <- if (!is.null(Sr)) suppressWarnings(as.numeric(attr(Sr, "n_eff"))) else NA_real_
  ne_sr <- if (length(ne_sr_raw) == 1L && is.finite(ne_sr_raw)) ne_sr_raw else NA_real_
  nu_W <- max(2.0, (if (is.finite(ne_sr) && ne_sr >= 4.0) ne_sr else as.numeric(max(sum(is_act), n))) - as.numeric(n_grp_act))

  # Cov(X_i - X_j) = 2 * Sigma_W -> test 0.5 * d2 against finite-sample Hotelling T^2 under complete linkage
  pair_ratio_95 <- function(i, j) {
    if (!is.null(Xp) && !is.null(S_inv)) {
      ok_c <- which(is.finite(Xp[i, ]) & is.finite(Xp[j, ]))
      if (length(ok_c) >= 2L) {
        p_d <- as.numeric(length(ok_c))
        dv <- Xp[i, ok_c] - Xp[j, ok_c]
        Si_sub <- if (length(ok_c) == ncol(Xp)) S_inv else tryCatch(solve(Sr[ok_c, ok_c, drop = FALSE]), error = function(e) diag(1.0 / pmax(diag(Sr)[ok_c], 1e-5), length(ok_c)))
        d2 <- max(0.0, sum(as.numeric(dv %*% Si_sub) * dv))
        nu_den <- max(1.0, nu_W - p_d + 1.0)
        t2_cut <- p_d * (nu_W / nu_den) * stats::qf(0.95, df1 = p_d, df2 = nu_den)
        return(if (is.finite(d2) && is.finite(t2_cut) && t2_cut > 0.0) (0.5 * d2) / t2_cut else Inf)
      }
    }
    if (!is.null(sh) && is.matrix(sh$X_sh) && is.matrix(sh$S_inv_sh) && nrow(sh$X_sh) == n) {
      dv_s <- sh$X_sh[i, ] - sh$X_sh[j, ]
      if (all(is.finite(dv_s)) && length(dv_s) >= 2L) {
        p_s <- as.numeric(length(dv_s))
        d2_s <- max(0.0, sum(as.numeric(dv_s %*% sh$S_inv_sh) * dv_s))
        nu_ds <- max(1.0, nu_W - p_s + 1.0)
        t2_s <- p_s * (nu_W / nu_ds) * stats::qf(0.95, df1 = p_s, df2 = nu_ds)
        return(if (is.finite(d2_s) && is.finite(t2_s) && t2_s > 0.0) (0.5 * d2_s) / t2_s else Inf)
      }
    }
    Inf
  }

  df$multiramet_sheet_consistent <- rep(NA, n)
  for (ct in dup_cats) {
    rows_c <- which(cats == ct)
    if (length(rows_c) < 2L || length(unique(pids[rows_c])) < 2L) next
    m <- length(rows_c)
    d_mat <- matrix(0.0, nrow = m, ncol = m)
    for (a in seq_len(m - 1L)) for (b in (a + 1L):m) {
      rv <- pair_ratio_95(rows_c[a], rows_c[b])
      d_mat[a, b] <- d_mat[b, a] <- if (is.finite(rv)) min(rv, 1e6) else 1e6
    }
    cl_id <- if (m == 2L) {
      if (d_mat[1L, 2L] <= 1.0) c(1L, 1L) else c(1L, 2L)
    } else {
      stats::cutree(stats::hclust(stats::as.dist(d_mat), method = "complete"), h = 1.0)
    }
    for (cid in unique(cl_id)) {
      comp <- which(cl_id == cid)
      g_idx <- rows_c[comp]
      df$multiramet_sheet_consistent[g_idx] <- (length(g_idx) >= 2L)
      if (length(g_idx) < 2L) next
      ref_r <- g_idx[which.max(rel_score[g_idx])]
      oth_r <- setdiff(g_idx, ref_r)
      oth_r <- oth_r[!is_typ[oth_r]]
      if (length(oth_r) == 0L) next
      for (col_sync in intersect(c("cda_predicted_taxon", "cda_second_taxon", "gmm_cluster", "misidentification_flag", "morphometric_outlier_flag", "triage_priority", "discordance_reason"), names(df))) {
        if (!is.na(df[[col_sync]][ref_r])) df[[col_sync]][oth_r] <- df[[col_sync]][ref_r]
      }
      if ("cda_posterior_prob" %in% names(df) && is.finite(df$cda_posterior_prob[ref_r])) {
        df$cda_posterior_prob[oth_r] <- pmax(df$cda_posterior_prob[oth_r], df$cda_posterior_prob[ref_r], na.rm = TRUE)
      }
    }
  }
  df
}
