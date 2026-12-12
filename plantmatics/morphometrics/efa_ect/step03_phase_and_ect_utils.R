if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/morphometrics/efa_ect/step03_phase_and_ect_utils.R
# Step 03 Fixed-Axis EFA Phase Unwinding, Direct Harmonic Power Calibration,
# Smooth Unified [-1, 1] Sublevel ECT, and Solidity-Locked ECT_PC1 Sign Helpers.
# ==============================================================================

.extract_harmonic_blocks_s03 <- function(harm_mat) {
  cn <- colnames(harm_mat)
  if (is.null(cn) || length(cn) < 4L) return(NULL)
  h_nums <- sort(unique(suppressWarnings(as.integer(gsub("[^0-9]", "", grep("^[ABCD]_?[0-9]+$", cn, value = TRUE))))))
  h_nums <- h_nums[is.finite(h_nums) & h_nums >= 1L]
  if (length(h_nums) == 0L) return(NULL)
  find_c <- function(p, h) {
    c1 <- paste0(p, h); c2 <- paste0(p, "_", h)
    if (c1 %in% cn) c1 else if (c2 %in% cn) c2 else NA_character_
  }
  a_c <- vapply(h_nums, function(h) find_c("A", h), character(1L))
  b_c <- vapply(h_nums, function(h) find_c("B", h), character(1L))
  c_c <- vapply(h_nums, function(h) find_c("C", h), character(1L))
  d_c <- vapply(h_nums, function(h) find_c("D", h), character(1L))
  ok <- !is.na(a_c) & !is.na(b_c) & !is.na(c_c) & !is.na(d_c)
  if (!any(ok)) return(NULL)
  list(h = h_nums[ok], a = a_c[ok], b = b_c[ok], c = c_c[ok], d = d_c[ok])
}

optimize_upright_efa_phase_r <- function(harm_mat, max_phi = 0.45 * pi, n_grid = 37L) {
  M <- as.matrix(harm_mat)
  storage.mode(M) <- "double"
  nr <- nrow(M)
  if (nr == 0L || ncol(M) < 4L) {
    attr(M, "efa_phase_unwound") <- TRUE
    return(list(coe = M, phi_rad = numeric(nr), asym_before = numeric(nr), asym_after = numeric(nr)))
  }
  blk <- .extract_harmonic_blocks_s03(M)
  if (is.null(blk) || length(blk$h) == 0L) {
    attr(M, "efa_phase_unwound") <- TRUE
    return(list(coe = M, phi_rad = rep(0.0, nr), asym_before = rep(NA_real_, nr), asym_after = rep(NA_real_, nr)))
  }
  A <- M[, blk$a, drop = FALSE]; B <- M[, blk$b, drop = FALSE]
  C <- M[, blk$c, drop = FALSE]; D <- M[, blk$d, drop = FALSE]
  h_ord <- as.numeric(blk$h)
  n_h <- length(h_ord)
  valid <- stats::complete.cases(A, B, C, D)
  phi_out <- rep(0.0, nr)
  asym_b <- rep(NA_real_, nr)
  asym_a <- rep(NA_real_, nr)
  if (!any(valid)) {
    attr(M, "efa_phase_unwound") <- TRUE
    return(list(coe = M, phi_rad = phi_out, asym_before = asym_b, asym_after = asym_a))
  }

  vi <- which(valid); nv <- length(vi)
  has_h1 <- (blk$h[1L] == 1L)
  if (has_h1 && nv >= 2L) {
    a1_m <- stats::median(A[vi, 1L], na.rm = TRUE); d1_m <- stats::median(D[vi, 1L], na.rm = TRUE)
    if (is.finite(a1_m) && is.finite(d1_m) && abs(a1_m) > 0.15 && abs(d1_m) > 0.05) {
      inv_pi <- vi[(A[vi, 1L] * a1_m < 0.0) & (D[vi, 1L] * d1_m < 0.0)]
      if (length(inv_pi) > 0L) {
        odd_k <- (as.integer(blk$h) %% 2L) == 1L
        A[inv_pi, odd_k] <- -A[inv_pi, odd_k]; B[inv_pi, odd_k] <- -B[inv_pi, odd_k]
        C[inv_pi, odd_k] <- -C[inv_pi, odd_k]; D[inv_pi, odd_k] <- -D[inv_pi, odd_k]
      }
    }
  }
  grid_phi <- seq(-max_phi, max_phi, length.out = max(11L, as.integer(n_grid)))
  step_c <- if (length(grid_phi) >= 2L) (grid_phi[2L] - grid_phi[1L]) else (0.05 * pi)
  step_f <- step_c / 4.0

  opt_chunk <- function(v_sub) {
    Av <- A[v_sub, , drop = FALSE]; Bv <- B[v_sub, , drop = FALSE]
    Cv <- C[v_sub, , drop = FALSE]; Dv <- D[v_sub, , drop = FALSE]
    nv_c <- length(v_sub); j0 <- rowSums(Bv^2 + Cv^2)
    a1_orig <- if (has_h1) Av[, 1L] else rep(0.0, nv_c)
    b1_orig <- if (has_h1) Bv[, 1L] else rep(0.0, nv_c)
    r1_orig <- sqrt(a1_orig^2 + b1_orig^2)
    check_pol <- has_h1 & (abs(a1_orig) > 0.15 * r1_orig) & (r1_orig > 1e-8)

    eval_j_scalar <- function(phi_s) {
      cs <- cos(h_ord * phi_s); sn <- sin(h_ord * phi_s)
      bt <- sweep(-Av, 2L, sn, "*") + sweep(Bv, 2L, cs, "*")
      ct <- sweep(Cv, 2L, cs, "*") + sweep(Dv, 2L, sn, "*")
      jv <- rowSums(bt^2 + ct^2)
      if (any(check_pol)) {
        a1_p <- a1_orig * cos(phi_s) + b1_orig * sin(phi_s)
        bad <- check_pol & (a1_p * a1_orig < 0.0)
        if (any(bad)) jv[bad] <- Inf
      }
      jv
    }
    best_j <- j0; best_phi <- rep(0.0, nv_c)
    for (gp in grid_phi) {
      jg <- eval_j_scalar(gp); imp <- is.finite(jg) & (jg < best_j)
      if (any(imp)) { best_j[imp] <- jg[imp]; best_phi[imp] <- gp }
    }
    eval_j_vec <- function(phi_v) {
      ang <- outer(phi_v, h_ord, "*"); cs <- cos(ang); sn <- sin(ang)
      bt <- -Av * sn + Bv * cs; ct <- Cv * cs + Dv * sn
      jv <- rowSums(bt^2 + ct^2)
      if (any(check_pol)) {
        a1_p <- a1_orig * cos(phi_v) + b1_orig * sin(phi_v)
        bad <- check_pol & (a1_p * a1_orig < 0.0)
        if (any(bad)) jv[bad] <- Inf
      }
      jv
    }
    phi0 <- best_phi
    for (off in seq(-step_c, step_c, length.out = 9L)) {
      cand <- pmax(-max_phi, pmin(max_phi, phi0 + off))
      jc <- eval_j_vec(cand); imp <- is.finite(jc) & (jc < best_j)
      if (any(imp)) { best_j[imp] <- jc[imp]; best_phi[imp] <- cand[imp] }
    }
    for (it in 1:2) {
      ang <- outer(best_phi, h_ord, "*"); cs <- cos(ang); sn <- sin(ang)
      at <- Av * cs + Bv * sn; bt <- -Av * sn + Bv * cs
      ct <- Cv * cs + Dv * sn; dt <- -Cv * sn + Dv * cs
      g1 <- 2.0 * rowSums(sweep(-at * bt + ct * dt, 2L, h_ord, "*"))
      g2 <- 2.0 * rowSums(sweep(at^2 - bt^2 + dt^2 - ct^2, 2L, h_ord^2, "*"))
      ok_n <- is.finite(g1) & is.finite(g2) & (g2 > 1e-10)
      if (!any(ok_n)) break
      delta <- rep(0.0, nv_c)
      delta[ok_n] <- pmax(-step_f, pmin(step_f, -g1[ok_n] / g2[ok_n]))
      cand <- pmax(-max_phi, pmin(max_phi, best_phi + delta))
      jc <- eval_j_vec(cand); imp <- is.finite(jc) & (jc < best_j)
      if (any(imp)) { best_j[imp] <- jc[imp]; best_phi[imp] <- cand[imp] }
    }
    worse <- !(is.finite(best_j) & (best_j <= j0))
    if (any(worse)) { best_phi[worse] <- 0.0; best_j[worse] <- j0[worse] }
    ang_f <- outer(best_phi, h_ord, "*"); cs_f <- cos(ang_f); sn_f <- sin(ang_f)
    list(a = Av * cs_f + Bv * sn_f, b = -Av * sn_f + Bv * cs_f, c = Cv * cs_f + Dv * sn_f, d = -Cv * sn_f + Dv * cs_f, phi = best_phi, ab = j0, aa = best_j)
  }

  n_w_ph <- if (nv >= 2000L && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(64L, ceiling(nv / 500L)) else 1L
  if (n_w_ph > 1L && exists("plantmatics_par_lapply", mode = "function")) {
    ch_ph <- parallel::splitIndices(nv, min(nv, n_w_ph))
    ph_res <- plantmatics_par_lapply(ch_ph, function(ci) opt_chunk(vi[ci]), mc.cores = n_w_ph, mc.preschedule = FALSE)
    M[vi, blk$a] <- do.call(rbind, lapply(ph_res, `[[`, "a")); M[vi, blk$b] <- do.call(rbind, lapply(ph_res, `[[`, "b"))
    M[vi, blk$c] <- do.call(rbind, lapply(ph_res, `[[`, "c")); M[vi, blk$d] <- do.call(rbind, lapply(ph_res, `[[`, "d"))
    phi_out[vi] <- unlist(lapply(ph_res, `[[`, "phi"), use.names = FALSE)
    asym_b[vi] <- unlist(lapply(ph_res, `[[`, "ab"), use.names = FALSE); asym_a[vi] <- unlist(lapply(ph_res, `[[`, "aa"), use.names = FALSE)
  } else {
    r1 <- opt_chunk(vi)
    M[vi, blk$a] <- r1$a; M[vi, blk$b] <- r1$b; M[vi, blk$c] <- r1$c; M[vi, blk$d] <- r1$d
    phi_out[vi] <- r1$phi; asym_b[vi] <- r1$ab; asym_a[vi] <- r1$aa
  }
  attr(M, "efa_phase_unwound") <- TRUE
  attr(M, "efa_phase_shift_rad") <- phi_out
  list(coe = M, phi_rad = phi_out, asym_before = asym_b, asym_after = asym_a)
}

.eval_harmonic_power_from_mat_s03 <- function(coe_m, max_h = 24L) {
  if (is.null(coe_m) || !is.matrix(coe_m) || nrow(coe_m) == 0L || ncol(coe_m) < 4L) return(NULL)
  h_max <- max(2L, as.integer(max_h))
  e_mat <- matrix(0.0, nrow = nrow(coe_m), ncol = h_max)
  for (h in seq_len(h_max)) {
    cols_h <- intersect(paste0(c("A", "B", "C", "D"), h), colnames(coe_m))
    if (length(cols_h) > 0L) e_mat[, h] <- 0.5 * rowSums(coe_m[, cols_h, drop = FALSE]^2, na.rm = TRUE)
  }
  ok_r <- rowSums(e_mat, na.rm = TRUE) > 1e-12
  if (!any(ok_r)) return(NULL)
  e_mat <- e_mat[ok_r, , drop = FALSE]
  cum_tot_m <- t(apply(e_mat, 1L, function(v) 100.0 * cumsum(v) / max(sum(v), 1e-12)))
  det_sub <- e_mat[, seq.int(2L, h_max), drop = FALSE]
  det_sum <- rowSums(det_sub)
  ok_d <- is.finite(det_sum) & (det_sum > 1e-12)
  cum_det_by_h <- rep(NA_real_, h_max)
  cum_det_by_h[1L] <- 0.0
  if (any(ok_d)) {
    det_cum_m <- t(apply(det_sub[ok_d, , drop = FALSE], 1L, function(v) 100.0 * cumsum(v) / max(sum(v), 1e-12)))
    if (is.null(dim(det_cum_m))) det_cum_m <- matrix(det_cum_m, nrow = 1L)
    cum_det_by_h[seq.int(2L, h_max)] <- apply(det_cum_m, 2L, stats::median, na.rm = TRUE)
  }
  list(
    power_by_h = colMeans(e_mat, na.rm = TRUE),
    cum_tot_by_h = apply(cum_tot_m, 2L, stats::median, na.rm = TRUE),
    cum_detail_by_h = cum_det_by_h
  )
}

.eval_harmonic_power_subset_s03 <- function(sub_coos, max_h = 24L) {
  n_s <- length(sub_coos)
  if (n_s == 0L) return(NULL)
  h_max <- max(2L, as.integer(max_h))
  has_m <- requireNamespace("Momocs", quietly = TRUE)
  coe_m <- NULL
  if (has_m) {
    coe_m <- tryCatch({
      o_sub <- Momocs::Out(sub_coos)
      o_sub <- Momocs::coo_scale(Momocs::coo_center(o_sub))
      as.matrix(Momocs::efourier(o_sub, nb.h = h_max, norm = FALSE, start = FALSE)$coe)
    }, error = function(e) NULL)
  }
  if (is.null(coe_m) || !is.matrix(coe_m) || nrow(coe_m) != n_s) {
    if (exists("compute_efourier_coords_pure", mode = "function")) {
      h_nms <- as.vector(outer(c("A", "B", "C", "D"), seq_len(h_max), function(x, y) paste0(x, y)))
      coe_m <- do.call(rbind, lapply(sub_coos, function(cc) compute_efourier_coords_pure(cc, nb_h = h_max, norm = FALSE, start = FALSE)))
      colnames(coe_m) <- h_nms
    } else return(NULL)
  }
  .eval_harmonic_power_from_mat_s03(coe_m, max_h = h_max)
}

calibrate_harmonic_power_direct_r <- function(
  out_obj = NULL,
  harm_mat = NULL,
  solidity_vec = NULL,
  nb_h = 12L,
  min_h = 6L,
  max_h = 24L,
  target_power = 0.99
) {
  min_h <- max(2L, as.integer(min_h))
  max_h <- max(min_h, as.integer(max_h))
  fb_h <- max(min_h, min(max_h, as.integer(if (is.null(nb_h) || is.na(nb_h)) 12L else nb_h)))
  coo_l <- if (is.list(out_obj) && !is.null(out_obj$coo)) out_obj$coo else if (is.list(out_obj)) out_obj else NULL
  use_hm <- is.matrix(harm_mat) && nrow(harm_mat) > 0L && ncol(harm_mat) >= (4L * min_h)
  if (!use_hm && (is.null(coo_l) || length(coo_l) == 0L)) {
    return(list(h_opt = fb_h, cum_pct = NA_real_, cum_detail_pct = NA_real_, power_by_h = NULL, cum_tot_by_h = NULL, cum_detail_by_h = NULL))
  }
  hm_max <- if (use_hm) {
    hn_m <- suppressWarnings(as.integer(gsub("[^0-9]", "", grep("^[ABCD][0-9]+$", colnames(harm_mat), value = TRUE))))
    if (any(is.finite(hn_m))) min(max_h, max(hn_m, na.rm = TRUE)) else min(max_h, ncol(harm_mat) %/% 4L)
  } else max_h
  eff_hm <- use_hm && (hm_max >= max_h || is.null(coo_l))
  n_tot <- if (eff_hm) nrow(harm_mat) else length(coo_l)
  sol <- if (!is.null(solidity_vec) && length(solidity_vec) == n_tot) {
    suppressWarnings(as.numeric(solidity_vec))
  } else if (is.list(out_obj) && !is.null(out_obj$fac) && ("solidity" %in% names(out_obj$fac))) {
    suppressWarnings(as.numeric(out_obj$fac$solidity))
  } else rep(NA_real_, n_tot)

  strat_idx <- if (n_tot > 240L && sum(is.finite(sol)) >= 20L) {
    qs <- stats::quantile(sol[is.finite(sol)], probs = c(0, 0.25, 0.50, 0.75, 1.0), na.rm = TRUE, names = FALSE)
    bins <- findInterval(ifelse(is.finite(sol), sol, stats::median(sol, na.rm = TRUE)), unique(qs), rightmost.closed = TRUE)
    unlist(lapply(sort(unique(bins)), function(b) {
      ib <- which(bins == b)
      if (length(ib) <= 60L) ib else ib[round(seq(1, length(ib), length.out = 60L))]
    }), use.names = FALSE)
  } else if (n_tot > 240L) round(seq(1, n_tot, length.out = 240L)) else seq_len(n_tot)
  strat_idx <- sort(unique(pmax(1L, pmin(n_tot, as.integer(strat_idx)))))

  tp <- if (is.null(target_power) || length(target_power) == 0L) 0.99 else suppressWarnings(as.numeric(target_power[1L]))
  thr_pct <- if (is.finite(tp) && tp <= 1.0) tp * 100.0 else if (is.finite(tp)) tp else 99.0

  eval_sub <- function(idx_v) {
    if (eff_hm) .eval_harmonic_power_from_mat_s03(harm_mat[idx_v, , drop = FALSE], max_h = hm_max)
    else .eval_harmonic_power_subset_s03(coo_l[idx_v], max_h = max_h)
  }

  pick_h_from_prof <- function(prof) {
    if (is.null(prof)) return(NULL)
    cv <- prof$cum_detail_by_h
    if (!any(is.finite(cv))) cv <- prof$cum_tot_by_h
    hit <- which(is.finite(cv) & (cv >= thr_pct))
    h_pick <- if (length(hit) > 0L) hit[1L] else length(cv)
    h_val <- max(min_h, min(max_h, as.integer(h_pick)))
    list(h_opt = h_val, cum_pct = as.numeric(prof$cum_tot_by_h[h_val]), cum_detail_pct = as.numeric(cv[h_val]))
  }

  prof_all <- eval_sub(strat_idx)
  res_all <- pick_h_from_prof(prof_all)
  if (is.null(res_all)) {
    return(list(h_opt = fb_h, cum_pct = NA_real_, cum_detail_pct = NA_real_, power_by_h = NULL, cum_tot_by_h = NULL, cum_detail_by_h = NULL))
  }
  h_opt <- res_all$h_opt; cum_pct <- res_all$cum_pct; cum_det <- res_all$cum_detail_pct

  dis_idx <- which(is.finite(sol) & sol < 0.72)
  if (length(dis_idx) >= 5L) {
    if (length(dis_idx) > 80L) {
      ord_d <- dis_idx[order(sol[dis_idx])]
      dis_idx <- sort(ord_d[round(seq(1, length(ord_d), length.out = 80L))])
    }
    prof_dis <- eval_sub(dis_idx)
    res_dis <- pick_h_from_prof(prof_dis)
    if (!is.null(res_dis) && res_dis$h_opt > h_opt) {
      h_opt <- res_dis$h_opt
      cum_pct <- min(c(cum_pct, res_dis$cum_pct), na.rm = TRUE)
      cum_det <- min(c(cum_det, res_dis$cum_detail_pct), na.rm = TRUE)
    }
  }
  list(
    h_opt = as.integer(h_opt), cum_pct = round(as.numeric(cum_pct), 4),
    cum_detail_pct = round(as.numeric(cum_det), 4),
    power_by_h = prof_all$power_by_h, cum_tot_by_h = prof_all$cum_tot_by_h,
    cum_detail_by_h = prof_all$cum_detail_by_h
  )
}

compute_smooth_unified_ect_r <- function(coo, num_thresh = 32L, num_dirs = 360L, smooth_passes = 1L) {
  if (is.null(coo) || !is.matrix(coo) || nrow(coo) < 6L || ncol(coo) < 2L) return(NULL)
  xy <- matrix(as.numeric(coo[, 1:2]), ncol = 2L)
  if (any(!is.finite(xy))) return(NULL)
  n_v <- nrow(xy)
  if (as.integer(smooth_passes) >= 1L && n_v >= 24L) {
    prev_i <- c(n_v, seq_len(n_v - 1L))
    next_i <- c(seq.int(2L, n_v), 1L)
    for (p in seq_len(as.integer(smooth_passes))) {
      xy <- 0.15 * xy[prev_i, , drop = FALSE] + 0.70 * xy + 0.15 * xy[next_i, , drop = FALSE]
    }
  }
  if (isTRUE(attr(coo, "lm3_xax_aligned"))) attr(xy, "lm3_xax_aligned") <- TRUE
  if (exists("compute_cycle_ect_r", mode = "function")) {
    compute_cycle_ect_r(xy, num_thresh = as.integer(num_thresh), num_dirs = as.integer(num_dirs))
  } else NULL
}

normalize_ect_matrix_to_unified_sublevel_r <- function(ect_mat, target_nr = 32L, target_nc = 360L, coo = NULL) {
  if (!is.null(coo) && is.matrix(coo) && nrow(coo) >= 6L && ncol(coo) >= 2L) {
    rec_m <- compute_smooth_unified_ect_r(coo, num_thresh = as.integer(target_nr), num_dirs = as.integer(target_nc))
    if (!is.null(rec_m)) return(rec_m)
  }
  if (is.null(ect_mat) || !is.matrix(ect_mat) || nrow(ect_mat) < 4L || ncol(ect_mat) < 4L) return(NULL)
  m <- if (exists(".resample_ect_directions_r", mode = "function")) {
    .resample_ect_directions_r(ect_mat, target_nr = as.integer(target_nr), target_nc = as.integer(target_nc))
  } else ect_mat
  if (is.null(m)) return(NULL)
  nr <- nrow(m); nc <- ncol(m)
  # Lift legacy [0, 1] superlevel matrices onto [-1, 1] sublevel grid via antipodal pairing (never mirror t onto -t)
  top_m <- mean(m[1L, ], na.rm = TRUE)
  bot_m <- mean(m[nr, ], na.rm = TRUE)
  if (is.finite(top_m) && is.finite(bot_m) && (top_m > bot_m + 0.25) && (bot_m < 0.25)) {
    r_src <- seq(0.0, 1.0, length.out = nr)
    t_grid <- seq(-1.0, 1.0, length.out = nr)
    if (nc >= 4L && (nc %% 2L == 0L)) {
      opp_cols <- ((seq_len(nc) - 1L + as.integer(nc %/% 2L)) %% nc) + 1L
      neg_i <- which(t_grid < 0.0); pos_i <- which(t_grid >= 0.0)
      out_m <- matrix(0.0, nrow = nr, ncol = nc)
      for (j in seq_len(nc)) {
        if (length(neg_i) > 0L) out_m[neg_i, j] <- stats::approx(r_src, m[, opp_cols[j]], xout = -t_grid[neg_i], rule = 2)$y
        if (length(pos_i) > 0L) out_m[pos_i, j] <- stats::approx(r_src, m[, j], xout = t_grid[pos_i], rule = 2)$y
      }
      m <- out_m
    } else {
      u_grid <- 0.5 * (t_grid + 1.0)
      for (j in seq_len(nc)) m[, j] <- stats::approx(r_src, m[rev(seq_len(nr)), j], xout = u_grid, rule = 2)$y
    }
  }
  m
}

resolve_ect_pc1_sign_target_r <- function(df, idx, fallback_vec = NULL) {
  if (is.data.frame(df) && length(idx) >= 3L) {
    if ("solidity" %in% names(df)) {
      sv <- -suppressWarnings(as.numeric(df$solidity[idx]))
      if (sum(is.finite(sv)) >= 3L && isTRUE(stats::sd(sv, na.rm = TRUE) > 1e-8)) return(sv)
    }
    if ("dissection_index" %in% names(df)) {
      dv <- suppressWarnings(as.numeric(df$dissection_index[idx]))
      if (sum(is.finite(dv)) >= 3L && isTRUE(stats::sd(dv, na.rm = TRUE) > 1e-8)) return(dv)
    }
  }
  if (!is.null(fallback_vec) && length(fallback_vec) >= max(idx, 0L)) {
    fv <- suppressWarnings(as.numeric(fallback_vec[idx]))
    if (sum(is.finite(fv)) >= 3L && isTRUE(stats::sd(fv, na.rm = TRUE) > 1e-8)) return(fv)
  }
  NULL
}
