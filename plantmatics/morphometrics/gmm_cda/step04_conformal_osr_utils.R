if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/morphometrics/gmm_cda/step04_conformal_osr_utils.R
# Run-scoped SQLite OSR reference resolution and distribution-free Mondrian
# (class-conditional) conformal open-set novelty p-values over fixed non-SVD
# harmonic + topological scalars (Vovk et al. 2005; Guan & Tibshirani 2022).
# Pure POSIX ERE compliant.
# ==============================================================================

STEP04_OSR_NON_SVD_COLS <- c(
  paste0("A", 1:6), paste0("D", 1:6),
  "log_centsize_mm", "blade_length_mm", "blade_width_mm",
  "total_basal_leaf_length_mm", "rosette_span_mm",
  "solidity", "dissection_index",
  "basal_cordate_index", "terminal_lobe_area_frac", "margin_serration_index",
  "sinus_indentation_ratio", "lateral_lobe_count", "petiole_to_blade_ratio",
  "ect_lobe_complexity", "phyllary_tip_melanism_l"
)

resolve_osr_reference_run_ids_r <- function(con, active_rid = "") {
  if (is.null(con) || !requireNamespace("DBI", quietly = TRUE) || !DBI::dbExistsTable(con, "otu_morphometrics")) {
    return(character(0))
  }
  flds <- tryCatch(DBI::dbListFields(con, "otu_morphometrics"), error = function(e) character(0))
  if (!all(c("run_id", "species_standardized") %in% flds)) return(character(0))
  rid_clean <- trimws(as.character(active_rid)[1L])
  if (is.na(rid_clean)) rid_clean <- ""

  # 1. Inspect available multi-species runs in otu_morphometrics (never pool across historical runs)
  run_stats <- tryCatch(
    DBI::dbGetQuery(
      con,
      "SELECT run_id, COUNT(DISTINCT species_standardized) AS n_sp, COUNT(*) AS n_rows FROM otu_morphometrics WHERE species_standardized LIKE 'Packera %' GROUP BY run_id HAVING COUNT(DISTINCT species_standardized) >= 2;"
    ),
    error = function(e) data.frame()
  )
  if (!is.data.frame(run_stats) || nrow(run_stats) == 0L) return(character(0))
  avail_rids <- trimws(as.character(run_stats$run_id))

  # 2. Exact match on active_rid first (multi-species run)
  if (nzchar(rid_clean) && (rid_clean %in% avail_rids)) return(rid_clean)

  # 3. Sibling discovery run under the exact same parent run prefix (e.g. dubia_.../01_eastern_discovery)
  if (nzchar(rid_clean) && grepl("/", rid_clean, fixed = TRUE)) {
    parts <- strsplit(rid_clean, "/", fixed = TRUE)[[1L]]
    parent_pfx <- parts[1L]
    cand_sibs <- c(
      paste0(parent_pfx, "/01_eastern_discovery"),
      paste0(parent_pfx, "/00_genus_wide/01_eastern_discovery"),
      paste0(parent_pfx, "/02_complex_triage"),
      paste0(parent_pfx, "/00_genus_wide/02_complex_triage")
    )
    hit_sib <- intersect(cand_sibs, avail_rids)
    if (length(hit_sib) > 0L) return(hit_sib[1L])
    same_parent <- avail_rids[startsWith(avail_rids, paste0(parent_pfx, "/"))]
    if (length(same_parent) > 0L) {
      sub_rs <- run_stats[match(same_parent, avail_rids), , drop = FALSE]
      return(as.character(sub_rs$run_id[order(-sub_rs$n_sp, -sub_rs$n_rows)][1L]))
    }
  }

  # 4. Fallback for standalone/flat intraspecific runs: pick strictly ONE latest matching multi-species run
  if (DBI::dbExistsTable(con, "pipeline_runs")) {
    pr <- tryCatch(
      DBI::dbGetQuery(con, "SELECT run_id, COALESCE(end_timestamp, start_timestamp) AS ts FROM pipeline_runs ORDER BY ts DESC;"),
      error = function(e) data.frame()
    )
    if (is.data.frame(pr) && nrow(pr) > 0L) {
      pr_rids <- intersect(trimws(as.character(pr$run_id)), avail_rids)
      if (length(pr_rids) > 0L) return(pr_rids[1L])
    }
  }
  as.character(run_stats$run_id[order(-run_stats$n_sp, -run_stats$n_rows)][1L])
}

.compute_loo_class_d2_r <- function(X_cls, S_inv, coords_cls = NULL, deme_radius_km = 10.0) {
  n_c <- nrow(X_cls)
  if (n_c < 3L) return(numeric(0))
  folds <- if (!is.null(coords_cls) && is.data.frame(coords_cls) && nrow(coords_cls) == n_c &&
               exists("build_taxon_blind_gathering_deme_folds", mode = "function")) {
    fv <- tryCatch(build_taxon_blind_gathering_deme_folds(coords_cls, n_obs = n_c, deme_radius_km = deme_radius_km), error = function(e) seq_len(n_c))
    if (length(unique(fv)) >= 2L) fv else seq_len(n_c)
  } else {
    seq_len(n_c)
  }
  d2_cal <- rep(NA_real_, n_c)
  u_f <- unique(folds)
  if (length(u_f) == n_c) {
    # Exact leave-one-out coordinate-wise median matching cent_db and clustered LOO branch
    for (i in seq_len(n_c)) {
      mu_loo <- apply(X_cls[-i, , drop = FALSE], 2L, stats::median, na.rm = TRUE)
      dv <- X_cls[i, ] - mu_loo
      d2_cal[i] <- max(0.0, as.numeric(t(dv) %*% S_inv %*% dv))
    }
  } else {
    for (fid in u_f) {
      te <- which(folds == fid); tr <- which(folds != fid)
      if (length(tr) < 2L) next
      mu_tr <- apply(X_cls[tr, , drop = FALSE], 2L, stats::median, na.rm = TRUE)
      dv <- sweep(X_cls[te, , drop = FALSE], 2L, mu_tr, "-")
      d2_cal[te] <- pmax(0.0, rowSums((dv %*% S_inv) * dv))
    }
  }
  d2_cal[is.finite(d2_cal)]
}

format_conformal_prediction_sets_r <- function(p_mat, sp_levels, alpha = 0.05) {
  if (is.null(p_mat) || !is.matrix(p_mat) || nrow(p_mat) == 0L || ncol(p_mat) == 0L) return(character(0))
  n_r <- nrow(p_mat); sp_c <- as.character(sp_levels)
  vapply(seq_len(n_r), function(i) {
    pv <- as.numeric(p_mat[i, ])
    if (!any(is.finite(pv))) return(NA_character_)
    hits <- which(is.finite(pv) & pv >= as.numeric(alpha))
    if (length(hits) == 0L) "NONE" else paste(sort(unique(sp_c[hits])), collapse = ";")
  }, character(1L))
}

.resolve_cal_scores_r <- function(cal_s_raw, cal_pool, min_cal_n = 8L) {
  n_raw <- length(cal_s_raw)
  if (n_raw >= 50L || (n_raw >= as.integer(min_cal_n) && length(cal_pool) < 100L)) return(sort(cal_s_raw))
  if (n_raw >= as.integer(min_cal_n) && length(cal_pool) >= 100L) {
    m_s <- stats::median(cal_s_raw, na.rm = TRUE); m_p <- stats::median(cal_pool, na.rm = TRUE)
    return(sort(cal_pool * (if (is.finite(m_s) && is.finite(m_p) && m_p > 1e-6) pmin(3.0, pmax(0.33, m_s / m_p)) else 1.0)))
  }
  sort(cal_pool)
}
compute_mondrian_conformal_osr_p_r <- function(
  d2_eval,
  X_ref,
  y_ref,
  sp_levels,
  S_inv,
  coords_ref = NULL,
  df_vec = NULL,
  min_cal_n = 8L
) {
  n_ev <- nrow(d2_eval); G <- length(sp_levels)
  if (n_ev == 0L || G == 0L) return(numeric(0))
  p_dim <- max(1L, ncol(X_ref))
  y_ref_chr <- as.character(y_ref)
  has_cr <- !is.null(coords_ref) && is.data.frame(coords_ref) && nrow(coords_ref) == nrow(X_ref)
  eval_sp_cal <- function(si) {
    ik <- which(y_ref_chr == sp_levels[si])
    if (length(ik) < 3L) return(NULL)
    c_sub <- if (has_cr) coords_ref[ik, , drop = FALSE] else NULL
    .compute_loo_class_d2_r(X_ref[ik, , drop = FALSE], S_inv, coords_cls = c_sub)
  }
  n_w_osr <- if (G >= 2L && nrow(X_ref) >= 60L && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(64L, G) else 1L
  cal_by_sp <- if (n_w_osr > 1L && exists("plantmatics_par_lapply", mode = "function")) plantmatics_par_lapply(seq_len(G), eval_sp_cal, mc.cores = n_w_osr, mc.preschedule = FALSE) else lapply(seq_len(G), eval_sp_cal)
  names(cal_by_sp) <- sp_levels
  cal_pool <- unlist(cal_by_sp, use.names = FALSE)
  cal_pool <- cal_pool[is.finite(cal_pool)]
  if (length(cal_pool) < as.integer(min_cal_n)) {
    d2_af <- ifelse(is.finite(d2_eval), d2_eval, Inf)
    min_d2 <- d2_af[cbind(seq_len(n_ev), max.col(-d2_af, ties.method = "first"))]
    min_d2[!is.finite(min_d2)] <- NA_real_
    df_u <- if (!is.null(df_vec) && length(df_vec) == n_ev) pmax(1L, as.integer(df_vec)) else rep(p_dim, n_ev)
    p_chi <- matrix(1.0 - stats::pchisq(d2_eval, df = matrix(df_u, nrow = n_ev, ncol = G)), nrow = n_ev, ncol = G)
    out_fb <- round(1.0 - stats::pchisq(min_d2, df = df_u), 6)
    attr(out_fb, "conformal_prediction_set") <- format_conformal_prediction_sets_r(p_chi, sp_levels, alpha = 0.05)
    return(out_fb)
  }

  # Exact probability-integral transform mapping partial-subspace D^2_df_i onto full dimension p_dim
  df_row <- if (!is.null(df_vec) && length(df_vec) == n_ev) pmax(1L, as.integer(df_vec)) else rep(as.integer(p_dim), n_ev)
  p_mat <- matrix(NA_real_, nrow = n_ev, ncol = G)
  for (si in seq_len(G)) {
    cal_s <- .resolve_cal_scores_r(cal_by_sp[[si]], cal_pool, min_cal_n = min_cal_n)
    n_cs <- length(cal_s); d_col <- d2_eval[, si]; ok_v <- is.finite(d_col)
    if (any(ok_v)) {
      d_raw <- pmax(0.0, d_col[ok_v]); df_ok <- df_row[ok_v]; d_eq <- d_raw
      need_map <- df_ok != as.integer(p_dim)
      if (any(need_map)) {
        lp_t <- stats::pchisq(d_raw[need_map], df = df_ok[need_map], lower.tail = FALSE, log.p = TRUE)
        eq_m <- stats::qchisq(lp_t, df = as.integer(p_dim), lower.tail = FALSE, log.p = TRUE)
        bad_m <- !is.finite(eq_m)
        if (any(bad_m)) eq_m[bad_m] <- d_raw[need_map][bad_m] * (as.numeric(p_dim) / as.numeric(df_ok[need_map][bad_m]))
        d_eq[need_map] <- pmax(0.0, eq_m)
      }
      p_mat[ok_v, si] <- (1.0 + (n_cs - findInterval(d_eq, cal_s, left.open = TRUE))) / (n_cs + 1.0)
    }
  }
  p_out <- vapply(seq_len(n_ev), function(i) {
    v <- p_mat[i, ]; v <- v[is.finite(v)]
    if (length(v) == 0L) NA_real_ else max(v)
  }, numeric(1L))
  res_p <- round(pmin(1.0, pmax(0.0, p_out)), 6)
  attr(res_p, "conformal_prediction_set") <- format_conformal_prediction_sets_r(p_mat, sp_levels, alpha = 0.05)
  res_p
}

compute_mondrian_conformal_from_d2_r <- function(
  d2_sp, sp_taxa, sp_raw, active_mask = NULL, p_dim = 4L, min_cal_n = 8L,
  centroid_is_sample_mean = FALSE, type_anchor_rows_list = NULL
) {
  n <- nrow(d2_sp); G <- length(sp_taxa)
  if (n == 0L || G == 0L) return(numeric(0))
  act_ok <- if (!is.null(active_mask) && length(active_mask) == n) as.logical(active_mask) else rep(TRUE, n)
  act_ok[is.na(act_ok)] <- FALSE
  sm_flags <- rep_len(as.logical(centroid_is_sample_mean), G); sm_flags[is.na(sm_flags)] <- FALSE
  cal_by_sp <- vector("list", G)
  for (si in seq_len(G)) {
    tx_s <- sp_taxa[si]
    ik <- which(act_ok & as.character(sp_raw) == tx_s & is.finite(d2_sp[, si]))
    if (!sm_flags[si] && !is.null(type_anchor_rows_list) && (tx_s %in% names(type_anchor_rows_list))) {
      ik_nt <- setdiff(ik, as.integer(type_anchor_rows_list[[tx_s]]))
      if (length(ik_nt) >= 3L) ik <- ik_nt
    }
    if (length(ik) >= 3L) {
      # Apply (n_s / (n_s - 1))^2 LOO mean-shift factor ONLY when centroid is the calibration sample mean
      n_s <- length(ik)
      loo_mult <- if (isTRUE(sm_flags[si])) ((n_s / max(1.0, n_s - 1.0))^2) else 1.0
      cal_by_sp[[si]] <- d2_sp[ik, si] * loo_mult
    }
  }
  cal_pool <- unlist(cal_by_sp, use.names = FALSE); cal_pool <- cal_pool[is.finite(cal_pool)]
  if (length(cal_pool) < as.integer(min_cal_n)) {
    d2_fin <- ifelse(is.finite(d2_sp), d2_sp, Inf)
    min_all <- d2_fin[cbind(seq_len(n), max.col(-d2_fin, ties.method = "first"))]
    min_all[!is.finite(min_all) | min_all < 0.0] <- 0.0
    p_chi2 <- matrix(1.0 - stats::pchisq(d2_sp, df = max(1L, as.integer(p_dim))), nrow = n, ncol = G)
    out_fb2 <- round(1.0 - stats::pchisq(min_all, df = max(1L, as.integer(p_dim))), 6)
    attr(out_fb2, "conformal_prediction_set") <- format_conformal_prediction_sets_r(p_chi2, sp_taxa, alpha = 0.05)
    return(out_fb2)
  }
  p_mat <- matrix(NA_real_, nrow = n, ncol = G)
  for (si in seq_len(G)) {
    cal_s <- .resolve_cal_scores_r(cal_by_sp[[si]], cal_pool, min_cal_n = min_cal_n)
    n_cs <- length(cal_s); d_col <- d2_sp[, si]; ok_v <- is.finite(d_col)
    if (any(ok_v)) p_mat[ok_v, si] <- (1.0 + (n_cs - findInterval(d_col[ok_v], cal_s, left.open = TRUE))) / (n_cs + 1.0)
  }
  p_out <- vapply(seq_len(n), function(i) {
    v <- p_mat[i, ]; v <- v[is.finite(v)]
    if (length(v) == 0L) NA_real_ else max(v)
  }, numeric(1L))
  res_p2 <- round(pmin(1.0, pmax(0.0, p_out)), 6)
  attr(res_p2, "conformal_prediction_set") <- format_conformal_prediction_sets_r(p_mat, sp_taxa, alpha = 0.05)
  res_p2
}
