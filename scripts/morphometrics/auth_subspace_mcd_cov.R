if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: scripts/morphometrics/auth_subspace_mcd_cov.R
# Morphometric subspace selection, robust medoid, FastMCD, and pooled covariance
# ==============================================================================

.fast_oneway_anova_fp <- function(v_vec, g_fac, min_n = 6L) {
  ok <- is.finite(v_vec) & !is.na(g_fac)
  n_ok <- sum(ok)
  if (n_ok < min_n) return(c(0.0, 1.0))
  gi <- as.integer(g_fac[ok])
  nk_all <- tabulate(gi, nbins = nlevels(g_fac))
  pos_g <- which(nk_all > 0L); k_eff <- length(pos_g)
  if (k_eff < 2L || n_ok <= k_eff) return(c(0.0, 1.0))
  vy <- v_vec[ok] - mean(v_vec[ok]); ss_tot <- sum(vy * vy)
  if (!is.finite(ss_tot) || ss_tot <= 1e-20) return(c(0.0, 1.0))
  gs <- as.numeric(rowsum(vy, gi, reorder = TRUE))
  ss_btw <- sum((gs * gs) / as.numeric(nk_all[pos_g]))
  ss_err <- max(0.0, ss_tot - ss_btw)
  df1 <- as.numeric(k_eff - 1L); df2 <- as.numeric(n_ok - k_eff)
  fv <- if (ss_err > 1e-15 * max(1.0, ss_tot)) (ss_btw / df1) / (ss_err / df2) else if (ss_btw > 0.0) Inf else 0.0
  pv <- if (is.finite(fv) && fv > 0.0) stats::pf(fv, df1, df2, lower.tail = FALSE) else if (is.infinite(fv)) 0.0 else 1.0
  c(if (is.finite(fv)) fv else 0.0, if (is.finite(pv)) pv else 1.0)
}

.select_morphometric_subspace_core <- function(X, group_vec = NULL, min_p = 2L, max_p = NULL, aux_df = NULL, allow_supervised_f = FALSE) {
  X <- as.matrix(X)
  M <- ncol(X); N <- nrow(X)
  if (M == 0L) return(character(0)); if (is.null(colnames(X))) colnames(X) <- paste0("V", seq_len(M))
  if (M <= min_p) return(colnames(X))
  valid_g <- if (!is.null(group_vec)) stats::na.omit(as.character(group_vec)) else character(0)
  valid_g <- valid_g[nzchar(valid_g) & !(valid_g %in% c("Unassigned_Packera", "Unknown"))]
  g_tab <- table(valid_g); g_tab_multi <- g_tab[g_tab >= 2L]
  N_min <- if (length(g_tab_multi) >= 2L) min(as.integer(g_tab_multi)) else N
  P_max <- if (N_min >= 6L) max(min_p, floor(N_min / 3)) else M
  if (length(g_tab_multi) >= 4L) {
    df_w_multi <- max(1L, as.integer(N) - length(g_tab_multi))
    n_q25 <- as.integer(stats::quantile(as.numeric(g_tab_multi), probs = 0.25, names = FALSE))
    eff_n <- max(N_min, min(n_q25, floor(df_w_multi / max(2L, length(g_tab_multi)))))
    P_max <- max(P_max, min(M, min(32L, floor(eff_n / 3L))))
  }
  if (isTRUE(allow_supervised_f) && length(g_tab_multi) >= 2L) {
    # Pooled within-group Ledoit-Wolf CDA estimates a single regularized W across df_W = N - G anchors,
    # scaling up to 48 multi-organ traits on large genus cohorts while preventing small-N overfitting.
    df_pooled <- max(1L, as.integer(N) - length(g_tab_multi))
    P_max_pooled <- max(min_p, min(48L, max(16L, floor(df_pooled / 15L)), floor(df_pooled / 3L)))
    P_max <- max(P_max, min(M, P_max_pooled))
  }
  if (!is.null(max_p) && length(max_p) == 1L && is.finite(as.numeric(max_p)) && as.numeric(max_p) >= 1) {
    P_max <- min(P_max, as.integer(max_p))
  }

  g_fac <- NULL
  if (isTRUE(allow_supervised_f) && !is.null(group_vec) && length(group_vec) == N && length(g_tab_multi) >= 2L) {
    g_chr <- as.character(group_vec)
    g_chr[!(g_chr %in% names(g_tab_multi))] <- NA_character_
    g_fac <- droplevels(factor(g_chr))
    if (nlevels(g_fac) < 2L) g_fac <- NULL
  }

  pc_idx <- grep("^PC[0-9]+$", colnames(X))
  non_pc_idx <- setdiff(seq_len(M), pc_idx)
  kept_pc_cols <- pc_idx
  if (length(pc_idx) >= 3L) {
    pc_nms <- colnames(X)[pc_idx]; raw_v_attr <- attr(X, "raw_pc_variances")
    v_obs <- apply(X[, pc_idx, drop = FALSE], 2, stats::var, na.rm = TRUE)
    if (!is.null(raw_v_attr) && length(raw_v_attr) > 0L) {
      hit_rv <- intersect(pc_nms, names(raw_v_attr))
      if (length(hit_rv) > 0L) {
        rv_m <- suppressWarnings(as.numeric(raw_v_attr[hit_rv])); ok_rv <- is.finite(rv_m) & (rv_m >= 0.0)
        if (any(ok_rv)) v_obs[match(hit_rv[ok_rv], pc_nms)] <- rv_m[ok_rv]
      }
    }
    v_obs[!is.finite(v_obs) | v_obs < 0.0] <- 0.0
    ord_v <- order(v_obs, decreasing = TRUE); k_m <- length(pc_idx)
    v_prop <- v_obs / max(sum(v_obs), 1e-12); v_prop_ranked <- v_prop[ord_v]
    # Finite-sample Horn (1965) + Dobriban & Owen (2019) deflated permutation Parallel Analysis (Q_95, B=49)
    pa_res <- local({
      had_s <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE); old_s <- if (had_s) get(".Random.seed", envir = .GlobalEnv, inherits = FALSE) else NULL
      on.exit({ if (had_s) assign(".Random.seed", old_s, envir = .GlobalEnv) else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv) }, add = TRUE)
      Z_pc <- X[, pc_idx, drop = FALSE]; storage.mode(Z_pc) <- "double"
      for (jj in seq_len(k_m)) { vj <- Z_pc[, jj]; fj <- is.finite(vj); mj <- if (any(fj)) mean(vj[fj]) else 0.0; vj[!fj] <- mj; sj <- stats::sd(vj); Z_pc[, jj] <- if (is.finite(sj) && sj > 1e-10) (vj - mj) / sj else 0.0 }
      set.seed(42L); B_pa <- 49L; n_pa <- nrow(Z_pc); ev_m <- matrix(0.0, nrow = k_m, ncol = B_pa); df_m <- matrix(1.0, nrow = k_m - 1L, ncol = B_pa)
      for (b in seq_len(B_pa)) {
        Zp <- Z_pc; for (jj in seq_len(k_m)) Zp[, jj] <- Z_pc[sample.int(n_pa), jj]
        cb <- crossprod(Zp) / max(1.0, as.numeric(n_pa - 1L)); cb <- 0.5 * (cb + t(cb))
        ev_b <- pmax(0.0, eigen(cb, symmetric = TRUE, only.values = TRUE)$values); ev_m[, b] <- ev_b / max(sum(ev_b), 1e-12)
        for (rr in seq_len(k_m - 1L)) df_m[rr, b] <- ev_b[rr] / max(sum(ev_b[rr:k_m]), 1e-12)
      }
      q_d <- min(0.99, 1.0 - 0.05 / max(1.0, as.numeric(k_m - 1L)))
      list(q95 = apply(ev_m, 1L, stats::quantile, probs = 0.95, names = FALSE, na.rm = TRUE), dq = apply(df_m, 1L, stats::quantile, probs = q_d, names = FALSE, na.rm = TRUE))
    })
    v_ord <- v_obs[ord_v]; tail_r <- vapply(seq_len(k_m - 1L), function(rr) v_ord[rr] / max(sum(v_ord[rr:k_m]), 1e-12), numeric(1L))
    hi_df <- which(is.finite(tail_r) & (tail_r >= pa_res$dq) & (v_prop_ranked[-k_m] >= 0.01))
    hi_pa <- which(is.finite(v_prop_ranked[-k_m]) & (v_prop_ranked[-k_m] >= pa_res$q95[-k_m]) & (v_prop_ranked[-k_m] >= (0.80 / k_m)))
    k_sel <- max(min(min_p, k_m), if (length(hi_df) > 0L) max(hi_df) else 0L, if (length(hi_pa) > 0L) max(hi_pa) else 0L)
    keep_pc <- sort(ord_v[seq_len(min(k_sel, k_m))])
    rem_pc <- setdiff(which(is.finite(v_prop) & v_prop >= 0.004), keep_pc)
    if (length(rem_pc) > 0L) {
      rescued <- integer(0)
      if (!is.null(aux_df) && is.data.frame(aux_df) && nrow(aux_df) == N) {
        dis_aux_cols <- intersect(c("solidity", "q25_solidity", "dissection_index"), names(aux_df))
        for (rp in rem_pc) {
          v_p <- X[, pc_idx[rp]]
          hit_r <- any(vapply(dis_aux_cols, function(ac) {
            va <- suppressWarnings(as.numeric(aux_df[[ac]]))
            ok <- is.finite(v_p) & is.finite(va)
            if (sum(ok) >= 8L && stats::sd(v_p[ok]) > 1e-8 && stats::sd(va[ok]) > 1e-8) {
              abs(suppressWarnings(stats::cor(v_p[ok], va[ok]))) >= 0.25
            } else FALSE
          }, logical(1)))
          if (isTRUE(hit_r)) rescued <- c(rescued, rp)
        }
      }
      if (!is.null(g_fac)) {
        p_rem <- vapply(rem_pc, function(rp) .fast_oneway_anova_fp(X[, pc_idx[rp]], g_fac, min_n = 8L)[2L], numeric(1L))
        rescued <- union(rescued, rem_pc[stats::p.adjust(p_rem, method = "BH") < 0.01])
      }
      if (length(rescued) > 0L) keep_pc <- sort(unique(c(keep_pc, rescued)))
    }
    if (length(keep_pc) < min_p) keep_pc <- seq_len(min(min_p, k_m))
    kept_pc_cols <- pc_idx[keep_pc]
  }

  cand_idx <- c(kept_pc_cols, non_pc_idx)
  if (length(cand_idx) <= P_max) return(colnames(X)[cand_idx])
  if (!is.null(g_fac)) {
    core_n <- min(length(kept_pc_cols), min(2L, P_max))
    core_idx <- if (core_n > 0L) kept_pc_cols[seq_len(core_n)] else integer(0)
    pool_idx <- setdiff(cand_idx, core_idx)
    if (length(pool_idx) > 0L && length(core_idx) < P_max) {
      g_ok <- which(!is.na(g_fac))
      M_pl <- X[g_ok, pool_idx, drop = FALSE]
      if (length(g_ok) >= 6L && !anyNA(M_pl) && all(is.finite(M_pl))) {
        gi_p <- as.integer(g_fac[g_ok]); nk_p <- tabulate(gi_p, nbins = nlevels(g_fac)); pg <- which(nk_p > 0L)
        if (length(pg) >= 2L && length(g_ok) > length(pg)) {
          Yc <- sweep(M_pl, 2L, colMeans(M_pl), "-")
          GS <- rowsum(Yc, gi_p, reorder = TRUE)
          st <- colSums(Yc * Yc); sb <- colSums((GS * GS) / as.numeric(nk_p[pg])); se <- pmax(0.0, st - sb)
          d1 <- as.numeric(length(pg) - 1L); d2 <- as.numeric(length(g_ok) - length(pg))
          f_pool <- ifelse(st > 1e-20, ifelse(se > 1e-15 * pmax(1.0, st), (sb / d1) / (se / d2), 0.0), 0.0)
          f_pool[!is.finite(f_pool)] <- 0.0
        } else f_pool <- numeric(length(pool_idx))
      } else {
        f_pool <- vapply(pool_idx, function(ci) .fast_oneway_anova_fp(X[, ci], g_fac, min_n = 6L)[1L], numeric(1L))
      }
      pick_pool <- pool_idx[order(f_pool, decreasing = TRUE)][seq_len(min(length(pool_idx), P_max - length(core_idx)))]
      final_idx <- cand_idx[cand_idx %in% c(core_idx, pick_pool)]
      return(colnames(X)[final_idx])
    }
  }
  colnames(X)[cand_idx[seq_len(P_max)]]
}

select_morphometric_subspace <- function(X, group_vec = NULL, min_p = 2L, max_p = NULL, aux_df = NULL, allow_supervised_f = FALSE) {
  sel <- .select_morphometric_subspace_core(X, group_vec = group_vec, min_p = min_p, max_p = max_p, aux_df = aux_df, allow_supervised_f = allow_supervised_f)
  message(sprintf("Subspace Selection (Horn Parallel Analysis / Broken-Stick & Williams & Titus 1988 P <= floor(N_min / 3)): retained P = %d / %d features.", length(sel), ncol(as.matrix(X))))
  sel
}

.prepare_anchor_feature_matrix <- function(df, feature_matrix = NULL, max_p = NULL, group_vec = NULL) {
  n <- nrow(df)
  if (is.null(feature_matrix)) {
    auto_cols <- unique(c(.discover_numeric_sorted_cols(names(df), "^PC[0-9]+$"), .discover_numeric_sorted_cols(names(df), "^ECT_PC[0-9]+(_std)?$")))
    if (length(auto_cols) == 0L) auto_cols <- .discover_numeric_sorted_cols(names(df), "^[AD][0-9]+$")
    if (length(auto_cols) == 0L) return(NULL)
    feature_matrix <- df[, auto_cols, drop = FALSE]
  }
  X <- as.matrix(feature_matrix)
  storage.mode(X) <- "double"
  if (nrow(X) != n || ncol(X) == 0L) return(NULL)
  if (is.null(colnames(X))) colnames(X) <- paste0("V", seq_len(ncol(X)))

  primary_cols <- grep("^PC[0-9]+$|^[AD]_?[0-9]+$", colnames(X))
  ect_p_cols <- grep("^ECT_PC[0-9]+(_std)?$", colnames(X))
  has_prim <- if (length(primary_cols) > 0L) rowSums(!is.finite(X[, primary_cols, drop = FALSE])) == 0L else rep(FALSE, n)
  has_ect_f <- if (length(ect_p_cols) >= 2L) rowSums(is.finite(X[, ect_p_cols, drop = FALSE])) >= 2L else rep(FALSE, n)
  min_req_f <- min(2L, ncol(X))
  has_feat <- has_prim | has_ect_f | (rowSums(is.finite(X)) >= min_req_f)
  if (sum(has_feat) < 2L) {
    has_feat <- rowSums(is.finite(X)) > 0L
  }

  keep_cols <- which(vapply(seq_len(ncol(X)), function(j) {
    v <- X[has_feat, j]
    v <- v[is.finite(v)]
    length(v) >= 3L && stats::var(v) > 1e-10
  }, logical(1)))
  if (length(keep_cols) == 0L) return(list(X = NULL, has_feat = has_feat))

  X_use <- X[, keep_cols, drop = FALSE]
  for (j in seq_len(ncol(X_use))) {
    bad_j <- !is.finite(X_use[, j])
    if (any(bad_j)) {
      med_j <- stats::median(X_use[!bad_j, j], na.rm = TRUE)
      X_use[bad_j, j] <- if (is.finite(med_j)) med_j else 0.0
    }
  }
  if (!any(grepl("^PC[0-9]+$", colnames(X_use))) && all(grepl("^[ABCD]_?[0-9]+$", colnames(X_use)))) {
    h_nums <- suppressWarnings(as.integer(gsub("[^0-9]", "", colnames(X_use))))
    if (!any(is.na(h_nums))) X_use <- X_use[, order(h_nums, colnames(X_use)), drop = FALSE]
  }
  dyn_cap <- if (!is.null(max_p) && length(max_p) == 1L && is.finite(as.numeric(max_p)) && as.numeric(max_p) >= 1) {
    as.integer(max_p)
  } else {
    max(2L, min(ncol(X_use), floor(max(sum(has_feat), 4L) / 4L), 15L))
  }
  X_use <- X_use[, seq_len(min(ncol(X_use), dyn_cap)), drop = FALSE]
  list(X = X_use, has_feat = has_feat)
}

.compute_robust_taxon_medoid <- function(X_sub, S_inv = NULL) {
  X_sub <- as.matrix(X_sub); m <- nrow(X_sub); p <- ncol(X_sub)
  if (m == 0L) return(rep(0.0, p))
  if (m == 1L) return(as.numeric(X_sub[1, ]))
  if (m <= 4L) return(as.numeric(apply(X_sub, 2, stats::median, na.rm = TRUE)))
  scale_mad <- function(M) {
    mads <- apply(M, 2, stats::mad, na.rm = TRUE); sds <- apply(M, 2, stats::sd, na.rm = TRUE)
    sweep(M, 2, ifelse(is.finite(mads) & mads > 1e-8, mads, ifelse(is.finite(sds) & sds > 1e-8, sds, 1.0)), "/")
  }
  if (m <= 600L) {
    if (is.null(S_inv)) {
      dmat <- as.matrix(stats::dist(scale_mad(X_sub), method = "euclidean"))
    } else {
      G <- X_sub %*% S_inv %*% t(X_sub); dg <- diag(G)
      dmat <- as.matrix(sqrt(pmax(outer(dg, dg, "+") - 2.0 * G, 0.0)))
    }
    row_d <- rowSums(dmat, na.rm = TRUE)
  } else {
    ref_idx <- unique(round(seq(1L, m, length.out = 400L)))
    if (is.null(S_inv)) {
      Z <- scale_mad(X_sub); Z_ref <- Z[ref_idx, , drop = FALSE]
      d2mat <- outer(rowSums(Z * Z), rowSums(Z_ref * Z_ref), "+") - 2.0 * tcrossprod(Z, Z_ref)
    } else {
      XS <- X_sub %*% S_inv; d_all <- rowSums(XS * X_sub)
      d2mat <- outer(d_all, d_all[ref_idx], "+") - 2.0 * tcrossprod(XS, X_sub[ref_idx, , drop = FALSE])
    }
    row_d <- rowSums(sqrt(pmax(d2mat, 0.0)), na.rm = TRUE)
  }
  core_idx <- order(row_d)[seq_len(min(m, max(2L, ceiling(0.60 * m))))]
  as.numeric(colMeans(X_sub[core_idx, , drop = FALSE]))
}

.mcd_consistency_factor <- function(alpha, p) {
  alpha <- min(0.99, max(0.50, as.numeric(alpha)))
  denom <- stats::pchisq(stats::qchisq(alpha, df = p), df = p + 2)
  if (is.finite(denom) && denom > 1e-8) (alpha / denom) else 1.0
}

.fit_fast_mcd_cov <- function(X_mat, q_used = NULL, seed = 42L, allow_parallel = TRUE) {
  X_mat <- as.matrix(X_mat); n_m <- nrow(X_mat); p_m <- ncol(X_mat)
  if (n_m < max(12L, p_m + 2L) || !requireNamespace("MASS", quietly = TRUE)) return(NULL)
  if (is.null(q_used)) q_used <- min(n_m - 1L, max(floor(0.80 * n_m), floor((n_m + p_m + 1L) / 2L)))
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  old_seed <- if (had_seed) get(".Random.seed", envir = .GlobalEnv, inherits = FALSE) else NULL
  on.exit({ if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv) else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv) }, add = TRUE)
  set.seed(as.integer(seed))
  if (n_m <= 250L) return(tryCatch(MASS::cov.rob(X_mat, method = "mcd", quantile.used = q_used), error = function(e) NULL))
  # Partitioned parallel FastMCD (Rousseeuw & Van Driessen 1999) + 2 full-sample C-steps across all n_m rows
  q_frac <- min(0.95, max(0.50, q_used / n_m)); n_blk <- min(32L, max(2L, as.integer(ceiling(n_m / 120L))))
  blk_cap <- min(n_m, n_blk * 350L); pool_idx <- if (blk_cap < n_m) round(seq(1L, n_m, length.out = blk_cap)) else seq_len(n_m)
  blocks <- split(pool_idx[sample.int(length(pool_idx))], rep_len(seq_len(n_blk), length(pool_idx)))
  fit_block <- function(bi) {
    set.seed(as.integer(seed) + as.integer(bi) * 1009L); Xb <- X_mat[blocks[[bi]], , drop = FALSE]; nb <- nrow(Xb)
    qb <- min(nb - 1L, max(floor(q_frac * nb), floor((nb + p_m + 1L) / 2L)))
    tryCatch(MASS::cov.rob(Xb, method = "mcd", quantile.used = qb), error = function(e) NULL)
  }
  cand_fits <- if (isTRUE(allow_parallel) && exists("packera_mclapply", mode = "function") && exists("resolve_packera_workers", mode = "function")) {
    packera_mclapply(seq_along(blocks), fit_block, mc.cores = resolve_packera_workers(64L, n_blk), mc.preschedule = FALSE)
  } else lapply(seq_along(blocks), fit_block)
  cand_fits <- Filter(function(f) !is.null(f) && !is.null(f$cov) && !is.null(f$center), cand_fits)
  if (length(cand_fits) == 0L) return(NULL)
  jit_diag <- diag(1e-6, nrow = p_m, ncol = p_m); best_ld <- Inf; best_res <- NULL
  for (cf in cand_fits) {
    c_cur <- as.numeric(cf$center); s_cur <- as.matrix(cf$cov) + jit_diag; ok_c <- TRUE
    for (c_step in 1:2) {
      d2 <- tryCatch(stats::mahalanobis(X_mat, center = c_cur, cov = s_cur), error = function(e) NULL)
      if (is.null(d2) || sum(is.finite(d2)) < q_used) { ok_c <- FALSE; break }
      X_inl <- X_mat[order(d2, na.last = TRUE)[seq_len(q_used)], , drop = FALSE]
      c_cur <- colMeans(X_inl); s_raw <- stats::cov(X_inl); s_cur <- s_raw + jit_diag
    }
    if (!ok_c) next
    ld <- tryCatch(as.numeric(determinant(s_cur, logarithm = TRUE)$modulus), error = function(e) Inf)
    if (is.finite(ld) && ld < best_ld) { best_ld <- ld; best_res <- list(center = c_cur, cov = s_raw) }
  }
  if (!is.null(best_res)) best_res else cand_fits[[1L]]
}

split_bimodal_anchor_pools <- function(
  df_sub = NULL, X_sub = NULL, is_dis_sub = NULL, allow_dis_fallback = FALSE,
  min_delta_bic = 10.0, min_submode_n = 5L, min_submode_frac = 0.15
) {
  n_k <- if (!is.null(X_sub)) nrow(as.matrix(X_sub)) else if (!is.null(df_sub)) nrow(df_sub) else 0L
  uni_out <- list(is_multimodal = FALSE, n_modes = 1L, mode_id = rep(1L, max(0L, n_k)),
                  modes = if (n_k > 0L) list(seq_len(n_k)) else list(), delta_bic = 0.0, method = "unimodal")
  if (n_k < 6L) return(uni_out)
  cand_vecs <- list()
  add_col <- function(key, v) {
    vn <- suppressWarnings(as.numeric(v))
    if (length(vn) == n_k && sum(is.finite(vn)) >= 5L && isTRUE(stats::sd(vn, na.rm = TRUE) > 1e-8)) cand_vecs[[key]] <<- vn
  }
  for (j in 1:4) {
    ek <- paste0("ECT_PC", j); ek_s <- paste0(ek, "_std"); pk <- paste0("PC", j)
    if (!is.null(df_sub) && is.data.frame(df_sub)) {
      if (ek %in% names(df_sub)) add_col(ek, df_sub[[ek]]) else if (ek_s %in% names(df_sub)) add_col(ek, df_sub[[ek_s]])
      if (pk %in% names(df_sub)) add_col(pk, df_sub[[pk]])
    }
    if (!is.null(X_sub) && !is.null(colnames(X_sub))) {
      if (!(ek %in% names(cand_vecs))) {
        if (ek %in% colnames(X_sub)) add_col(ek, X_sub[, ek]) else if (ek_s %in% colnames(X_sub)) add_col(ek, X_sub[, ek_s])
      }
      if (!(pk %in% names(cand_vecs)) && (pk %in% colnames(X_sub))) add_col(pk, X_sub[, pk])
    }
  }
  if (length(cand_vecs) == 0L && !is.null(X_sub)) {
    Xm <- as.matrix(X_sub)
    for (j in seq_len(min(6L, ncol(Xm)))) add_col(paste0("X", j), Xm[, j])
  }
  min_req <- max(as.integer(min_submode_n), as.integer(ceiling(as.numeric(min_submode_frac) * n_k)))
  if (length(cand_vecs) >= 1L && n_k >= (2L * min_req) && requireNamespace("mclust", quietly = TRUE)) {
    M_mm <- do.call(cbind, cand_vecs)
    for (j in seq_len(ncol(M_mm))) {
      bad <- !is.finite(M_mm[, j])
      if (any(bad)) M_mm[bad, j] <- stats::median(M_mm[!bad, j], na.rm = TRUE)
      sc <- max(stats::mad(M_mm[, j]), stats::sd(M_mm[, j]), 1e-6)
      M_mm[, j] <- (M_mm[, j] - stats::median(M_mm[, j])) / sc
    }
    p_cap <- max(1L, min(ncol(M_mm), 8L, as.integer(floor(n_k / 4L))))
    M_mm <- M_mm[, seq_len(p_cap), drop = FALSE]
    m_nms <- if (ncol(M_mm) == 1L) c("E", "V") else c("EII", "VII", "EEI", "VVI")
    f1 <- tryCatch(mclust::Mclust(M_mm, G = 1L, modelNames = m_nms, verbose = FALSE), error = function(e) NULL)
    max_g <- min(3L, as.integer(floor(n_k / min_req)))
    if (!is.null(f1) && is.finite(f1$bic[1L]) && max_g >= 2L) {
      best_fg <- NULL; best_bic <- -Inf; best_dbic <- 0.0
      for (g_try in 2L:max_g) {
        fg <- tryCatch(mclust::Mclust(M_mm, G = g_try, modelNames = m_nms, verbose = FALSE), error = function(e) NULL)
        if (is.null(fg) || !is.finite(fg$bic[1L])) next
        dbic <- as.numeric(fg$bic[1L] - f1$bic[1L])
        cls_g <- as.integer(fg$classification)
        tab_g <- tabulate(cls_g, nbins = g_try)
        if (is.finite(dbic) && (dbic >= as.numeric(min_delta_bic)) && all(tab_g >= min_req) && (fg$bic[1L] > best_bic)) {
          best_fg <- fg; best_bic <- as.numeric(fg$bic[1L]); best_dbic <- dbic
        }
      }
      if (!is.null(best_fg)) {
        cid <- as.integer(best_fg$classification)
        return(list(is_multimodal = TRUE, n_modes = as.integer(best_fg$G[1L]), mode_id = cid,
                    modes = unname(split(seq_len(n_k), cid)), delta_bic = best_dbic, method = "mclust_ect_pc"))
      }
    }
  }
  if (isTRUE(allow_dis_fallback) && !is.null(is_dis_sub) && length(is_dis_sub) == n_k) {
    d_m <- !is.na(is_dis_sub) & as.logical(is_dis_sub)
    if (sum(d_m) >= 3L && sum(!d_m) >= 3L) {
      cid <- ifelse(d_m, 2L, 1L)
      return(list(is_multimodal = TRUE, n_modes = 2L, mode_id = cid,
                  modes = list(which(!d_m), which(d_m)), delta_bic = NA_real_, method = "heteroblastic_fallback"))
    }
  }
  uni_out
}

.estimate_pooled_within_cov <- function(X_use, taxa_vec, det_tier, valid_pool, df = NULL) {
  p <- ncol(X_use)
  u_pool_tx <- setdiff(unique(taxa_vec[valid_pool]), "Unassigned_Packera")
  build_resid <- function(tx) {
    idx_gold <- which(valid_pool & (taxa_vec == tx) & (det_tier == "Tier_1_Gold"))
    idx_gs <- which(valid_pool & (taxa_vec == tx) & (det_tier %in% c("Tier_1_Gold", "Tier_1b_Author_Hypothesis", "Tier_2_Silver")))
    idx_tx <- if (length(idx_gs) >= 3L) idx_gs else which(valid_pool & (taxa_vec == tx))
    if (length(idx_tx) < 3L) return(NULL)
    X_t <- X_use[idx_tx, , drop = FALSE]
    mm_t <- split_bimodal_anchor_pools(df_sub = if (!is.null(df)) df[idx_tx, , drop = FALSE] else NULL, X_sub = X_t)
    if (isTRUE(mm_t$is_multimodal) && length(mm_t$modes) >= 2L) {
      diff_t <- matrix(0.0, nrow = nrow(X_t), ncol = p)
      for (pm in mm_t$modes) {
        med_m <- .compute_robust_taxon_medoid(X_t[pm, , drop = FALSE])
        diff_t[pm, ] <- sweep(X_t[pm, , drop = FALSE], 2, med_m, "-")
      }
    } else {
      med_t <- if (length(idx_gold) >= 3L) .compute_robust_taxon_medoid(X_use[idx_gold, , drop = FALSE]) else .compute_robust_taxon_medoid(X_t)
      diff_t <- sweep(X_t, 2, med_t, "-")
    }
    nz_mask <- rowSums(diff_t^2) > 1e-12
    if (sum(nz_mask) >= 2L) diff_t <- diff_t[nz_mask, , drop = FALSE]
    if (length(idx_gs) < 3L && nrow(diff_t) >= 5L) {
      r_norm <- sqrt(rowSums(diff_t^2))
      keep_r <- r_norm <= stats::quantile(r_norm, probs = 0.75, na.rm = TRUE)
      if (sum(keep_r) >= 3L) diff_t <- diff_t[keep_r, , drop = FALSE]
    }
    df_scale <- sqrt(nrow(X_t) / max(1.0, nrow(X_t) - 1.0))
    diff_t * df_scale
  }
  resid_blocks <- if (length(u_pool_tx) >= 2L && sum(valid_pool) >= 120L && exists("packera_mclapply", mode = "function") && exists("resolve_packera_workers", mode = "function")) {
    packera_mclapply(u_pool_tx, build_resid, mc.cores = resolve_packera_workers(64L, length(u_pool_tx)), mc.preschedule = FALSE)
  } else {
    lapply(u_pool_tx, build_resid)
  }
  resid_blocks <- Filter(Negate(is.null), resid_blocks)
  if (length(resid_blocks) > 0L) {
    R_all <- do.call(rbind, resid_blocks)
    if (nrow(R_all) >= (p + 2L)) {
      if (nrow(R_all) >= 12L && exists("fit_student_t_loc_scatter_r", mode = "function")) {
        st_fit <- tryCatch(fit_student_t_loc_scatter_r(R_all, nu = 5.0), error = function(e) NULL)
        if (!is.null(st_fit) && !is.null(st_fit$cov)) return(st_fit$cov + diag(1e-5, nrow = p, ncol = p))
      }
      return(stats::cov(R_all) + diag(1e-5, nrow = p, ncol = p))
    }
  }
  v_diag <- apply(X_use[valid_pool, , drop = FALSE], 2, stats::var, na.rm = TRUE)
  v_diag[!is.finite(v_diag) | v_diag <= 1e-8] <- 1.0
  diag(v_diag, nrow = p, ncol = p)
}

.compute_type_shrinkage_gamma <- function(n_eff_type, n_ref, type_prior_mult = 2.5, max_gamma = 0.35) {
  n_t <- max(0.0, as.numeric(n_eff_type))
  if (!is.finite(n_t) || n_t <= 0.0) return(0.0)
  n_r <- max(1.0, as.numeric(n_ref))
  min(as.numeric(max_gamma), (type_prior_mult * n_t) / (n_r + type_prior_mult * n_t))
}

.count_effective_type_gatherings <- function(df, row_idx) {
  k_len <- length(row_idx)
  if (k_len == 0L) return(0.0)
  if (!is.null(df) && "exsiccatae_key" %in% names(df)) {
    ek <- trimws(as.character(df$exsiccatae_key[row_idx]))
    valid_ek <- !is.na(ek) & nzchar(ek) & !(tolower(ek) %in% c("na", "none", "null", "unknown"))
    n_distinct_ek <- length(unique(ek[valid_ek]))
    n_no_ek <- sum(!valid_ek)
    return(as.numeric(max(1L, n_distinct_ek + n_no_ek)))
  }
  as.numeric(max(1L, k_len))
}
