if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/morphometrics/gmm_cda/step04_size_subspace_utils.R
# Step 04 Physical Size Integrity, Zero Shape-to-Size Fabrication on Uncalibrated
# Sheets, Escofier-Pages Block-Balanced CDA Scaling, and Compact Multi-Block +
# Conformal Size-Envelope Open-Set Recognition (Vovk et al. 2005).
# Pure POSIX ERE compliant.
# ==============================================================================

is_step04_physical_size_col <- function(cols) {
  if (is.null(cols) || length(cols) == 0L) return(logical(0))
  cs <- as.character(cols)
  is_rat <- grepl("(_ratio|_delta|_ar|_ar_std|aspect_ratio|flatness_ratio)(_std)?$", cs)
  is_sz <- grepl("(centsize|_mm2?|_cm|rosette_span|basal_leaf_length)(_std)?$", cs)
  is_sz & !is_rat
}

impute_step04_zero_size_fabrication_r <- function(X_raw, df, ref_mask, group_vec = NULL) {
  X_out <- as.matrix(X_raw); storage.mode(X_out) <- "double"
  n <- nrow(X_out); p <- ncol(X_out)
  if (n == 0L || p == 0L) return(X_out)
  cal_ok <- if (exists("is_step04_calibrated_mm", mode = "function")) is_step04_calibrated_mm(df) else rep(TRUE, n)
  sz_idx <- which(is_step04_physical_size_col(colnames(X_out)))
  ns_idx <- setdiff(seq_len(p), sz_idx)

  if (length(ns_idx) > 0L) {
    X_ns <- X_out[, ns_idx, drop = FALSE]
    if (any(!is.finite(X_ns)) && exists("impute_matrix_iterative_pca_r", mode = "function")) {
      X_ns <- impute_matrix_iterative_pca_r(X_ns, ref_mask = ref_mask)
    }
    for (j in seq_len(ncol(X_ns))) {
      na_j <- !is.finite(X_ns[, j])
      if (any(na_j)) {
        rv <- X_ns[ref_mask, j]; rv <- rv[is.finite(rv)]
        X_ns[na_j, j] <- if (length(rv) > 0L) stats::median(rv) else 0.0
      }
    }
    X_out[, ns_idx] <- X_ns
  }

  if (length(sz_idx) > 0L) {
    cal_rows <- which(cal_ok)
    if (length(cal_rows) >= 6L) {
      X_sz_cal <- X_out[cal_rows, sz_idx, drop = FALSE]
      ref_cal <- as.logical(ref_mask[cal_rows])
      if (any(!is.finite(X_sz_cal)) && ncol(X_sz_cal) >= 2L && exists("impute_matrix_iterative_pca_r", mode = "function")) {
        X_sz_cal <- impute_matrix_iterative_pca_r(X_sz_cal, ref_mask = ref_cal, max_iter = 5L, n_comp = min(3L, ncol(X_sz_cal) - 1L))
      }
      for (j in seq_len(ncol(X_sz_cal))) {
        na_j <- !is.finite(X_sz_cal[, j])
        if (any(na_j)) {
          rv <- X_sz_cal[ref_cal, j]; rv <- rv[is.finite(rv)]
          X_sz_cal[na_j, j] <- if (length(rv) > 0L) stats::median(rv) else 0.0
        }
      }
      X_out[cal_rows, sz_idx] <- X_sz_cal
    }
    # Active training anchors with known taxon whose sheet was uncalibrated get their OWN taxon's calibrated size mean
    # (contributing zero within-taxon residual dx = 0), while passive/query uncalibrated rows stay NA_real_ (zero fabrication).
    uncal_act <- which(!cal_ok & as.logical(ref_mask))
    if (length(uncal_act) > 0L) {
      gv <- if (!is.null(group_vec) && length(group_vec) == n) as.character(group_vec) else rep("", n)
      for (j in sz_idx) {
        all_cal_v <- X_out[cal_ok & as.logical(ref_mask), j]; all_cal_v <- all_cal_v[is.finite(all_cal_v)]
        fb_m <- if (length(all_cal_v) > 0L) mean(all_cal_v) else 0.0
        for (ri in uncal_act) {
          if (!is.finite(X_out[ri, j])) {
             same_tx <- which(cal_ok & as.logical(ref_mask) & gv == gv[ri])
             tv <- X_out[same_tx, j]; tv <- tv[is.finite(tv)]
             X_out[ri, j] <- if (length(tv) >= 2L) mean(tv) else fb_m
          }
        }
      }
    }
    X_out[!cal_ok & !as.logical(ref_mask), sz_idx] <- NA_real_
  }
  X_out
}

scale_step04_cda_blocks_r <- function(X_in, active_idx) {
  X_sc <- as.matrix(X_in); storage.mode(X_sc) <- "double"
  cn <- colnames(X_sc); p <- ncol(X_sc)
  if (p < 3L || length(active_idx) < 10L) return(X_sc)
  is_sz <- is_step04_physical_size_col(cn)
  is_pc <- grepl("^PC[0-9]+$", cn)
  is_ect <- grepl("^(ECT_PC|ect_|rosette_ECT)", cn)
  is_ont <- grepl("^(ontogeny_|heteroblasty_|Cauline_|cauline_|basal_vs_cauline_)", cn)
  is_rep <- grepl("^(log1p_capitulum|involucre_|phyllary_|corymb_)", cn)
  is_rt <- grepl("^(root_|stolon_)", cn)
  is_vs <- grepl("^(vest_|axil_wool_)", cn)
  is_mi <- grepl("^micro_", cn)
  is_bn <- grepl("^bench_", cn)
  blk <- ifelse(is_pc, "Outline", ifelse(is_ect, "ECT", ifelse(is_sz, "Size",
         ifelse(is_ont, "Ontogeny", ifelse(is_rep, "Reproductive", ifelse(is_rt, "RootHabit",
         ifelse(is_vs, "Vestiture", ifelse(is_mi, "Micro_Organ", ifelse(is_bn, "Bench_Anatomy", "MarginBase")))))))))
  for (bnm in unique(blk)) {
    bi <- which(blk == bnm)
    Xb <- X_sc[active_idx, bi, drop = FALSE]
    Xb <- sweep(Xb, 2L, colMeans(Xb, na.rm = TRUE), "-")
    Xb[!is.finite(Xb)] <- 0.0
    sd_b <- apply(Xb, 2L, stats::sd)
    ok_b <- which(is.finite(sd_b) & sd_b > 1e-7)
    if (length(ok_b) == 0L) next
    # Normalize each feature to unit anchor SD, then scale block by 1 / sigma_1 (Escofier-Pages block parity)
    X_sc[, bi[ok_b]] <- sweep(X_sc[, bi[ok_b], drop = FALSE], 2L, sd_b[ok_b], "/")
    Z_sub <- sweep(Xb[, ok_b, drop = FALSE], 2L, sd_b[ok_b], "/") / sqrt(max(1.0, nrow(Xb) - 1.0))
    s1 <- tryCatch(svd(Z_sub, nu = 0L, nv = 0L)$d[1L], error = function(e) 1.0)
    if (is.finite(s1) && s1 > 1e-6) {
      wt_mult <- if (identical(bnm, "Size")) 1.15 else 1.0
      X_sc[, bi[ok_b]] <- (X_sc[, bi[ok_b], drop = FALSE] / s1) * wt_mult
    }
  }
  X_sc
}

project_uncalibrated_cda_subspace_r <- function(df, X_raw_post_scale, grand_mean, group_means, S_reg, priors, Z_all_full, post_probs) {
  n <- nrow(X_raw_post_scale); p <- ncol(X_raw_post_scale); g <- nrow(group_means)
  cal_ok <- if (exists("is_step04_calibrated_mm", mode = "function")) is_step04_calibrated_mm(df) else rep(TRUE, n)
  sz_idx <- which(is_step04_physical_size_col(colnames(X_raw_post_scale)))
  ns_idx <- setdiff(seq_len(p), sz_idx)
  uncal_i <- which(!cal_ok)
  if (length(uncal_i) == 0L || length(sz_idx) == 0L || length(ns_idx) < 2L) return(list(Z_all_full = Z_all_full, post_probs = post_probs))

  S_oo <- S_reg[ns_idx, ns_idx, drop = FALSE]
  S_oo_inv <- tryCatch(solve(S_oo), error = function(e) diag(1.0 / pmax(diag(S_oo), 1e-5), length(ns_idx)))
  X_u_oo <- X_raw_post_scale[uncal_i, ns_idx, drop = FALSE]
  for (jc in seq_len(ncol(X_u_oo))) {
    na_c <- !is.finite(X_u_oo[, jc])
    if (any(na_c)) X_u_oo[na_c, jc] <- grand_mean[ns_idx[jc]]
  }
  # Exact marginal Bayes posterior over non-size subspace O
  lp_u <- matrix(0.0, nrow = length(uncal_i), ncol = g, dimnames = list(NULL, rownames(group_means)))
  for (k in seq_len(g)) {
    dv <- sweep(X_u_oo, 2L, group_means[k, ns_idx], "-")
    lp_u[, k] <- log(priors[k]) - 0.5 * pmax(0.0, rowSums((dv %*% S_oo_inv) * dv))
  }
  lp_max <- lp_u[cbind(seq_len(nrow(lp_u)), max.col(ifelse(is.finite(lp_u), lp_u, -Inf), ties.method = "first"))]
  pp_u <- exp(lp_u - lp_max); pp_u <- pp_u / pmax(rowSums(pp_u, na.rm = TRUE), 1e-12)
  post_probs[uncal_i, ] <- pp_u

  # Conditional within-species expectation E[X - grand_mean | X_O] under S_reg (free of between-species shape->size bias)
  S_om <- S_reg[ns_idx, sz_idx, drop = FALSE]
  dx_oo <- sweep(X_u_oo, 2L, grand_mean[ns_idx], "-")
  dx_full_u <- matrix(0.0, nrow = length(uncal_i), ncol = p)
  dx_full_u[, ns_idx] <- dx_oo
  dx_full_u[, sz_idx] <- dx_oo %*% (S_oo_inv %*% S_om)
  attr(post_probs, "dx_uncal_cond") <- list(rows = uncal_i, dx = dx_full_u, df_ns = length(ns_idx))
  list(Z_all_full = Z_all_full, post_probs = post_probs)
}

compute_block_balanced_osr_metrics_r <- function(df, active_taxa, taxa_vec, det_tier, is_type_specimen, is_noise_vec, auth_w, active_anchor_mask = NULL) {
  n <- nrow(df)
  is_nov_nm <- function(x) grepl("^Packera[[:space:]]+sp\\.?([[:space:]]+nov\\.?)?$", trimws(as.character(x)), ignore.case = TRUE)
  sp_taxa <- active_taxa[grepl("^Packera[[:space:]]+", active_taxa) & !is_nov_nm(active_taxa)]
  if (length(sp_taxa) < 2L || n < 10L) return(NULL)

  cal_ok <- if (exists("is_step04_calibrated_mm", mode = "function")) is_step04_calibrated_mm(df) else rep(TRUE, n)
  mts <- if ("morph_tier_source" %in% names(df)) as.character(df$morph_tier_source) else rep("Basal_Rosette", n)
  is_bas <- is.na(mts) | !(mts %in% c("Cauline_Only_Fallback", "Transitional_Passive"))
  gold_m <- !is_noise_vec & is_bas & !is.na(taxa_vec) & (taxa_vec %in% sp_taxa) & (is_type_specimen | det_tier == "Tier_1_Gold")
  act_m <- if (!is.null(active_anchor_mask) && length(active_anchor_mask) == n) (!is.na(active_anchor_mask) & as.logical(active_anchor_mask) & is_bas & !is_noise_vec & !is.na(taxa_vec) & (taxa_vec %in% sp_taxa)) else rep(FALSE, n)
  ref_m <- if (sum(act_m) >= 12L) act_m else if (sum(gold_m) >= 12L) gold_m else (!is_noise_vec & is_bas & !is.na(taxa_vec) & (taxa_vec %in% sp_taxa) & (is_type_specimen | det_tier %in% c("Tier_1_Gold", "Tier_2_Silver")))
  # Ensure rare species with < 4 pure Gold anchors retain their MCD-clean Silver/active anchors
  for (tx_r in sp_taxa) {
    if (sum(ref_m & taxa_vec == tx_r) < 4L) {
      fb_r <- !is_noise_vec & is_bas & !is.na(taxa_vec) & (taxa_vec == tx_r) & (act_m | is_type_specimen | det_tier %in% c("Tier_1_Gold", "Tier_2_Silver"))
      if (sum(fb_r) < 3L) fb_r <- !is_noise_vec & is_bas & !is.na(taxa_vec) & (taxa_vec == tx_r)
      ref_m[fb_r] <- TRUE
    }
  }
  if (sum(ref_m) < 10L) return(NULL)

  pick_num <- function(cands) {
    hit <- intersect(cands, names(df))
    if (length(hit) == 0L) return(matrix(numeric(0), nrow = n, ncol = 0L))
    M <- as.matrix(df[, hit, drop = FALSE]); storage.mode(M) <- "double"
    keep <- vapply(seq_len(ncol(M)), function(j) sum(is.finite(M[ref_m, j])) >= 8L && isTRUE(stats::sd(M[ref_m, j], na.rm = TRUE) > 1e-6), logical(1L))
    M[, keep, drop = FALSE]
  }
  B_out <- pick_num(paste0("PC", 1:4))
  B_ect <- pick_num(c(paste0("ECT_PC", 1:4), "ect_lobe_complexity"))
  B_mar <- pick_num(c("solidity", "dissection_index", "basal_cordate_index", "aspect_ratio", "petiole_to_blade_ratio", "margin_serration_index"))

  # Build log10 physical size matrix strictly on calibrated rows
  sz_raw <- list()
  add_log_sz <- function(nm, col_cands) {
    hc <- intersect(col_cands, names(df))
    if (length(hc) == 0L) return()
    vv <- suppressWarnings(as.numeric(df[[hc[1L]]]))
    vv[!cal_ok] <- NA_real_
    if (!grepl("^log", hc[1L])) { vv[!is.finite(vv) | vv <= 1e-4] <- NA_real_; vv <- log10(vv) }
    if (sum(is.finite(vv[ref_m])) >= 8L && isTRUE(stats::sd(vv[ref_m], na.rm = TRUE) > 1e-6)) sz_raw[[nm]] <<- vv
  }
  add_log_sz("log_cs", c("log_centsize_mm", "area_mm2"))
  add_log_sz("log_bl", c("log_blade_length_mm", "blade_length_mm"))
  add_log_sz("log_bw", c("log_blade_width_mm", "blade_width_mm"))
  add_log_sz("log_tl", c("log_total_basal_leaf_length_mm", "total_basal_leaf_length_mm"))
  add_log_sz("log_rs", c("log_rosette_span_mm", "rosette_span_mm"))
  add_log_sz("log_ph", c("log_plant_height_cm", "plant_height_cm"))
  B_sz <- if (length(sz_raw) > 0L) do.call(cbind, sz_raw) else matrix(numeric(0), nrow = n, ncol = 0L)

  compress_block <- function(M, max_k = 3L, row_ok = rep(TRUE, n), mult = 1.0) {
    if (ncol(M) == 0L) return(NULL)
    r_fit <- which(ref_m & row_ok & rowSums(is.finite(M)) >= 1L)
    if (length(r_fit) < 8L) return(NULL)
    mu <- vapply(seq_len(ncol(M)), function(j) stats::median(M[r_fit, j], na.rm = TRUE), numeric(1L))
    sdv <- vapply(seq_len(ncol(M)), function(j) { s <- stats::sd(M[r_fit, j], na.rm = TRUE); if (is.finite(s) && s > 1e-6) s else 1.0 }, numeric(1L))
    Z <- sweep(sweep(M, 2L, mu, "-"), 2L, sdv, "/")
    has_r <- row_ok & (rowSums(is.finite(Z)) >= max(1L, ceiling(0.5 * ncol(Z))))
    Z_imp <- Z; Z_imp[!is.finite(Z_imp)] <- 0.0
    sv <- tryCatch(svd(Z_imp[r_fit, , drop = FALSE]), error = function(e) NULL)
    if (is.null(sv)) return(NULL)
    k_b <- min(as.integer(max_k), ncol(sv$v), sum(sv$d > 1e-5))
    if (k_b < 1L) return(NULL)
    s1 <- sv$d[1L] / sqrt(max(1.0, length(r_fit) - 1.0))
    sc <- (Z_imp %*% sv$v[, seq_len(k_b), drop = FALSE]) / max(s1, 1e-6) * mult
    sc[!has_r, ] <- NA_real_
    sc
  }

  blks <- Filter(Negate(is.null), list(
    Outline = compress_block(B_out, 3L), ECT = compress_block(B_ect, 3L),
    Margin = compress_block(B_mar, 3L), Size = compress_block(B_sz, 3L, row_ok = cal_ok, mult = 1.15)
  ))
  if (length(blks) < 2L) return(NULL)
  Z_all <- do.call(cbind, blks); d_tot <- ncol(Z_all)
  if (any(!is_bas)) Z_all[!is_bas, ] <- NA_real_
  sz_cols_z <- if ("Size" %in% names(blks)) seq(d_tot - ncol(blks$Size) + 1L, d_tot) else integer(0)

  # Pooled Ledoit-Wolf within-species covariance across active reference anchors
  G <- length(sp_taxa); cent_z <- matrix(0.0, nrow = G, ncol = d_tot, dimnames = list(sp_taxa, NULL))
  res_l <- list()
  for (k in seq_len(G)) {
    rk <- which(ref_m & taxa_vec == sp_taxa[k])
    for (jc in seq_len(d_tot)) {
      vv <- Z_all[rk, jc]; wk <- pmax(auth_w[rk], 0.25); ok <- is.finite(vv)
      cent_z[k, jc] <- if (sum(ok) >= 2L) sum(vv[ok] * wk[ok]) / sum(wk[ok]) else stats::median(Z_all[ref_m, jc], na.rm = TRUE)
    }
    if (length(rk) >= 3L) {
      dk <- sweep(Z_all[rk, , drop = FALSE], 2L, cent_z[k, ], "-")
      dk[!is.finite(dk)] <- 0.0
      res_l[[length(res_l) + 1L]] <- dk
    }
  }
  R_p <- do.call(rbind, res_l)
  S_pool <- if (!is.null(R_p) && nrow(R_p) >= 10L) compute_ledoit_wolf_cov(stats::cov(R_p) + diag(1e-5, d_tot), X_centered = R_p, n_obs = nrow(R_p)) else diag(1.0, d_tot)

  # Evaluate exact observed-block Mahalanobis D2 mapped onto common d_tot scale via exact probability-integral transform
  pat_str <- apply(is.finite(Z_all), 1L, function(r) paste(which(r), collapse = ","))
  d2_joint <- matrix(NA_real_, nrow = n, ncol = G, dimnames = list(NULL, sp_taxa))
  df_vec <- rep(as.integer(d_tot), n)
  for (pt in unique(pat_str)) {
    if (!nzchar(pt)) next
    oc <- as.integer(strsplit(pt, ",", fixed = TRUE)[[1L]])
    if (length(oc) < 2L) next
    ri <- which(pat_str == pt); df_vec[ri] <- length(oc)
    S_sub <- S_pool[oc, oc, drop = FALSE]
    S_inv_u <- tryCatch(solve(S_sub), error = function(e) diag(1.0 / pmax(diag(S_sub), 1e-4), length(oc)))
    Z_ri <- Z_all[ri, oc, drop = FALSE]
    for (k in seq_len(G)) {
      dv <- sweep(Z_ri, 2L, cent_z[k, oc], "-")
      d2_raw <- pmax(0.0, rowSums((dv %*% S_inv_u) * dv))
      if (length(oc) == d_tot) {
        d2_joint[ri, k] <- d2_raw
      } else {
        lp_t <- stats::pchisq(d2_raw, df = length(oc), lower.tail = FALSE, log.p = TRUE)
        d2_eq <- stats::qchisq(lp_t, df = d_tot, lower.tail = FALSE, log.p = TRUE)
        bad_eq <- !is.finite(d2_eq)
        if (any(bad_eq)) d2_eq[bad_eq] <- d2_raw[bad_eq] * (d_tot / length(oc))
        d2_joint[ri, k] <- pmax(0.0, d2_eq)
      }
    }
  }

  # Unified max-standardized joint + Size-envelope Mondrian conformal nonconformity score (Vovk et al. 2005)
  q95_tot <- stats::qchisq(0.95, df = max(1L, d_tot))
  s_mat <- d2_joint / q95_tot
  if (length(sz_cols_z) >= 1L) {
    S_sz <- S_pool[sz_cols_z, sz_cols_z, drop = FALSE]
    S_sz_inv <- tryCatch(solve(S_sz), error = function(e) diag(1.0 / pmax(diag(S_sz), 1e-4), length(sz_cols_z)))
    cal_i <- which(cal_ok & rowSums(is.finite(Z_all[, sz_cols_z, drop = FALSE])) == length(sz_cols_z))
    if (length(cal_i) > 0L) {
      q95_s <- stats::qchisq(0.95, df = length(sz_cols_z))
      Z_sz_c <- Z_all[cal_i, sz_cols_z, drop = FALSE]
      for (k in seq_len(G)) {
        dv_s <- sweep(Z_sz_c, 2L, cent_z[k, sz_cols_z], "-")
        d2_sk <- pmax(0.0, rowSums((dv_s %*% S_sz_inv) * dv_s))
        s_mat[cal_i, k] <- pmax(s_mat[cal_i, k], d2_sk / q95_s)
        d2_joint[cal_i, k] <- d2_joint[cal_i, k] + 2.0 * pmax(0.0, d2_sk - q95_s)
      }
    }
  }
  cal_by_k <- vector("list", G)
  for (k in seq_len(G)) {
    ik <- which(ref_m & (is_type_specimen | det_tier == "Tier_1_Gold") & taxa_vec == sp_taxa[k] & is.finite(s_mat[, k]))
    if (length(ik) < 8L) ik <- which(ref_m & taxa_vec == sp_taxa[k] & is.finite(s_mat[, k]))
    if (length(ik) >= 3L) {
      # Preserve exact Vovk et al. (2005) exchangeability without upper-tail truncation
      loo_f <- (length(ik) / max(1.0, length(ik) - 1.0))^2
      cal_by_k[[k]] <- s_mat[ik, k] * loo_f
    }
  }
  s_pool <- unlist(cal_by_k, use.names = FALSE); s_pool <- s_pool[is.finite(s_pool)]
  p_eff <- matrix(NA_real_, nrow = n, ncol = G)
  for (k in seq_len(G)) {
    cal_k <- if (length(cal_by_k[[k]]) >= 20L) cal_by_k[[k]] else s_pool
    if (length(cal_k) >= 19L) {
      cal_s <- sort(cal_k); n_c <- length(cal_s); vals <- s_mat[, k]; ok_v <- is.finite(vals)
      if (any(ok_v)) p_eff[ok_v, k] <- (1.0 + (n_c - findInterval(vals[ok_v], cal_s, left.open = TRUE))) / (n_c + 1.0)
    } else {
      p_eff[, k] <- 1.0 - stats::pchisq(s_mat[, k] * stats::qchisq(0.95, df = d_tot), df = d_tot)
    }
  }

  sp_raw <- if ("species_standardized" %in% names(df)) as.character(df$species_standardized) else as.character(taxa_vec)
  yi_sp <- ifelse(!is.na(sp_raw) & grepl("^Packera[[:space:]]+", sp_raw) & !is_nov_nm(sp_raw), sp_raw, as.character(taxa_vec))
  d2_fin <- ifelse(is.finite(d2_joint), d2_joint, Inf)
  self_c <- match(yi_sp, sp_taxa); has_sc <- which(!is.na(self_c))
  d2_oth <- d2_fin; if (length(has_sc) > 0L) d2_oth[cbind(has_sc, self_c[has_sc])] <- Inf
  best_o <- max.col(-d2_oth, ties.method = "first"); best_d <- d2_oth[cbind(seq_len(n), best_o)]; ok_o <- is.finite(best_d)
  min_d2 <- rep(NA_real_, n); min_tx <- rep(NA_character_, n)
  min_d2[ok_o] <- round(as.numeric(best_d[ok_o]), 4); min_tx[ok_o] <- sp_taxa[best_o[ok_o]]
  osr_p <- vapply(seq_len(n), function(i) { v <- p_eff[i, ]; v <- v[is.finite(v)]; if (length(v) == 0L) NA_real_ else round(max(v), 6) }, numeric(1L))
  cps <- format_conformal_prediction_sets_r(p_eff, sp_taxa, alpha = 0.05)
  list(min_congener_mahal_d2 = min_d2, min_congener_taxon = min_tx, open_set_novelty_p = osr_p, open_set_df = rep(as.integer(d_tot), n), conformal_prediction_set = cps)
}
