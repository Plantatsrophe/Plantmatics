# Step 03 Point-1-Preserving Winding, OTU-Anchored ECT PCA & Step 02 Trait Agg
.step03_ect_traits_ensure_deps <- function() {
  if (exists("plantmatics_source_once", mode = "function")) {
    plantmatics_source_once("plantmatics/core/r_bridge/db_utils.R", "plantmatics_par_lapply")
    plantmatics_source_once("plantmatics/morphometrics/efa_ect/step03_config_scale_utils.R", c("discover_step03_photometry_cols", "STEP03_LEAF_ARCH_MED_COLS"))
    plantmatics_source_once("plantmatics/morphometrics/dissected_and_eco/dissected_leaf_utils.R", c("read_numpy_ect_r", "compute_cycle_ect_r"))
    plantmatics_source_once("plantmatics/morphometrics/efa_ect/step03_phase_and_ect_utils.R", c("compute_smooth_unified_ect_r", "normalize_ect_matrix_to_unified_sublevel_r", "resolve_ect_pc1_sign_target_r"))
    return(invisible(TRUE))
  }
  for (pair in list(
    list(!exists("plantmatics_par_lapply", mode = "function"), c("plantmatics/core/r_bridge/db_utils.R", "db_utils.R")),
    list(!exists("discover_step03_photometry_cols", mode = "function") || !exists("STEP03_LEAF_ARCH_MED_COLS"), c("plantmatics/morphometrics/efa_ect/step03_config_scale_utils.R", "step03_config_scale_utils.R")),
    list(!exists("read_numpy_ect_r", mode = "function") || !exists("compute_cycle_ect_r", mode = "function"), c("plantmatics/morphometrics/dissected_and_eco/dissected_leaf_utils.R", "dissected_leaf_utils.R")),
    list(!exists("compute_smooth_unified_ect_r", mode = "function"), c("plantmatics/morphometrics/efa_ect/step03_phase_and_ect_utils.R", "step03_phase_and_ect_utils.R"))
  )) if (isTRUE(pair[[1L]])) for (p in pair[[2L]]) if (file.exists(p)) { source(p); break }
}

.col_medians_fast <- function(M) {
  nr <- nrow(M); nc <- ncol(M); cn <- colnames(M)
  out <- if (nr == 0L || nc == 0L) rep(NA_real_, nc) else if (nr == 1L) as.numeric(M[1L, ]) else if (nr == 2L && !anyNA(M)) {
    as.numeric(0.5 * (M[1L, ] + M[2L, ]))
  } else if (nr == 3L && !anyNA(M)) {
    r1 <- M[1L, ]; r2 <- M[2L, ]; r3 <- M[3L, ]; as.numeric(r1 + r2 + r3 - pmin(r1, r2, r3) - pmax(r1, r2, r3))
  } else if (requireNamespace("matrixStats", quietly = TRUE)) {
    as.numeric(matrixStats::colMedians(M, na.rm = TRUE))
  } else as.numeric(apply(M, 2L, stats::median, na.rm = TRUE))
  if (!is.null(cn)) names(out) <- cn
  out
}

.med_scalar_fast <- function(x) {
  xf <- x[is.finite(x)]; k <- length(xf)
  if (k == 0L) NA_real_ else if (k == 1L) xf[1L] else if (k == 2L) 0.5 * (xf[1L] + xf[2L]) else if (k == 3L) xf[1L] + xf[2L] + xf[3L] - min(xf) - max(xf) else stats::median(xf)
}

.step03_parse_abaxial_vec <- function(v, n) {
  if (is.null(v) || length(v) == 0L) return(rep(FALSE, n))
  v <- rep_len(v, n)
  if (is.logical(v)) return(!is.na(v) & v)
  if (is.numeric(v)) return(is.finite(v) & (v == 1))
  s <- tolower(trimws(as.character(v))); !is.na(s) & (s %in% c("true", "t", "1", "1.0"))
}

.step03_composite_keys <- function(df) {
  n <- nrow(df); if (n == 0L) return(character(0))
  pids <- if ("plant_individual_id" %in% names(df)) { p <- suppressWarnings(as.integer(df$plant_individual_id)); p[is.na(p)] <- 0L; p } else rep(0L, n)
  paste(trimws(as.character(df$catalogNumber)), pids, sep = "\r")
}

.fast_truncated_right_svd_r <- function(Z_mat, k_req = 8L) {
  Z_mat <- as.matrix(Z_mat); storage.mode(Z_mat) <- "double"
  nr <- nrow(Z_mat); nc <- ncol(Z_mat)
  k <- min(as.integer(k_req), nr, nc)
  if (k < 1L) return(NULL)
  if (nr < min(300L, nc) && nc >= 500L) {
    eg <- tryCatch(eigen(tcrossprod(Z_mat), symmetric = TRUE), error = function(e) NULL)
    if (!is.null(eg) && length(eg$values) >= k) {
      d_all <- sqrt(pmax(as.numeric(eg$values[seq_len(k)]), 0.0))
      keep <- which(d_all > 1e-12)
      if (length(keep) >= 1L) {
        U_k <- eg$vectors[, keep, drop = FALSE]
        V_k <- sweep(crossprod(Z_mat, U_k), 2L, d_all[keep], "/")
        return(list(d = d_all[keep], v = V_k))
      }
    }
  }
  if (nr >= 200L && nc >= 200L && k <= min(nr, nc) - 2L && requireNamespace("RSpectra", quietly = TRUE)) {
    sv_r <- tryCatch({
      had_s <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
      old_s <- if (had_s) get(".Random.seed", envir = .GlobalEnv, inherits = FALSE) else NULL
      on.exit({ if (had_s) assign(".Random.seed", old_s, envir = .GlobalEnv) else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv) }, add = TRUE)
      set.seed(42L)
      RSpectra::svds(Z_mat, k = k, nu = 0L, nv = k, opts = list(tol = 1e-12, maxitr = 1000L, ncv = min(nr, nc, max(2L * k + 10L, 24L))))
    }, error = function(e) NULL)
    if (!is.null(sv_r) && is.matrix(sv_r$v) && ncol(sv_r$v) >= 1L && all(is.finite(sv_r$d))) {
      return(list(d = as.numeric(sv_r$d), v = sv_r$v))
    }
  }
  tryCatch(svd(Z_mat, nu = 0L, nv = k), error = function(e) NULL)
}

ensure_clockwise_keep_start_r <- function(coo) {
  if (is.null(coo)) return(coo)
  attrs <- attributes(coo)
  if (is.data.frame(coo)) coo <- as.matrix(coo)
  if (!is.matrix(coo) || ncol(coo) < 2L || nrow(coo) < 3L) return(coo)
  storage.mode(coo) <- "double"; x <- coo[, 1L]; y <- coo[, 2L]
  if (any(!is.finite(x)) || any(!is.finite(y))) return(coo)
  sa2 <- sum(x * c(y[-1L], y[1L]) - c(x[-1L], x[1L]) * y)
  if (is.finite(sa2) && sa2 > 0.0) {
    out <- coo[c(1L, seq.int(nrow(coo), 2L, by = -1L)), , drop = FALSE]; colnames(out) <- colnames(coo)
    for (ak in setdiff(names(attrs), c("dim", "dimnames"))) attr(out, ak) <- attrs[[ak]]
    return(out)
  }
  coo
}

extract_step03_leaf_ect_vectors <- function(contours_list, fac_df, masks_dir = NULL, num_thresh = 32L, num_dirs = 360L) {
  .step03_ect_traits_ensure_deps()
  n_leaves <- if (!is.null(fac_df) && is.data.frame(fac_df)) nrow(fac_df) else length(contours_list)
  if (is.null(n_leaves) || n_leaves == 0L) {
    return(list(ect_mat = matrix(numeric(0), 0L, 0L), complexity = numeric(0), lobe_sym = numeric(0),
      bilateral_asym = numeric(0), valid = logical(0), ect_sym_mats = list(), sym_vecs = list(), ect_sym_dim = 0L))
  }
  ect_dirs <- character(0)
  if (!is.null(masks_dir) && length(masks_dir) >= 1L && !is.na(masks_dir[1L]) && nzchar(trimws(as.character(masks_dir[1L])))) {
    md_clean <- sub("/+$", "", trimws(as.character(masks_dir[1L])))
    ect_dirs <- c(ect_dirs, md_clean, file.path(dirname(md_clean), "ect"))
  }
  ect_dirs <- unique(c(ect_dirs, "data/ect")); ect_dirs <- ect_dirs[dir.exists(ect_dirs)]
  has_df <- !is.null(fac_df) && is.data.frame(fac_df) && nrow(fac_df) == n_leaves
  cat_v <- if (has_df && "catalogNumber" %in% names(fac_df)) { c0 <- trimws(as.character(fac_df$catalogNumber)); c0[is.na(c0)] <- ""; c0 } else rep("", n_leaves)
  pid_v <- if (has_df && "plant_individual_id" %in% names(fac_df)) { p <- suppressWarnings(as.integer(fac_df$plant_individual_id)); p[is.na(p)] <- 0L; p } else rep(0L, n_leaves)
  lid_v <- if (has_df && "leaf_id" %in% names(fac_df)) { l <- suppressWarnings(as.integer(fac_df$leaf_id)); ifelse(is.na(l), seq_len(n_leaves), l) } else seq_len(n_leaves)
  sid_v <- if (has_df && "shape_id" %in% names(fac_df)) { s <- trimws(as.character(fac_df$shape_id)); s[is.na(s)] <- ""; s } else rep("", n_leaves)
  ep_v <- if (has_df && "ect_path" %in% names(fac_df)) { e <- trimws(as.character(fac_df$ect_path)); e[is.na(e)] <- ""; e } else rep("", n_leaves)
  n_w <- if (n_leaves >= 32L && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(64L, ceiling(n_leaves / 32L)) else 1L
  chunks <- parallel::splitIndices(n_leaves, max(1L, min(n_leaves, n_w)))
  run_pl <- function(X, FUN) if (n_w > 1L && exists("plantmatics_par_lapply", mode = "function")) plantmatics_par_lapply(X, FUN, mc.cores = n_w, mc.preschedule = FALSE) else lapply(X, FUN)

  has_coos <- !is.null(contours_list) && length(contours_list) > 0L
  coo_nms <- if (has_coos) names(contours_list) else NULL; rn_df <- if (has_df) rownames(fac_df) else NULL
  ncc_v <- if (has_df && "n_lamina_components" %in% names(fac_df)) suppressWarnings(as.integer(fac_df$n_lamina_components)) else rep(1L, n_leaves)
  ev_v <- if (has_df && "enclosed_void_frac" %in% names(fac_df)) suppressWarnings(as.numeric(fac_df$enclosed_void_frac)) else rep(0.0, n_leaves)
  qfr_v <- if (has_df && "qc_flag_reason" %in% names(fac_df)) toupper(trimws(as.character(fac_df$qc_flag_reason))) else rep("", n_leaves)
  is_nj_v <- (!is.na(ncc_v) & ncc_v > 1L) | (is.finite(ev_v) & ev_v > 0.020) | (!is.na(qfr_v) & grepl("ENCLOSED_INTERLOBE_VOID|MULTI_COMPONENT_PINNAE", qfr_v))

  # Only probe/read *_ect.npy files for non-Jordan or contourless leaves (skips ~98% redundant disk opens)
  cp_vec <- rep("", n_leaves); target_nr <- as.integer(num_thresh); target_nc <- as.integer(num_dirs)
  need_npy_idx <- which(is_nj_v | rep(!has_coos, n_leaves))
  if (length(need_npy_idx) > 0L && (length(ect_dirs) > 0L || any(nzchar(ep_v[need_npy_idx])))) {
    npy_chunks <- parallel::splitIndices(length(need_npy_idx), max(1L, min(length(need_npy_idx), n_w)))
    pr_res <- run_pl(npy_chunks, function(pos_vec) {
      idx_vec <- need_npy_idx[pos_vec]; m <- length(idx_vec); cp_o <- rep("", m); nr_o <- integer(m); nc_o <- integer(m)
      for (k in seq_len(m)) {
        i <- idx_vec[k]; cands <- if (nzchar(ep_v[i])) ep_v[i] else character(0)
        for (ed in ect_dirs) {
          if (nzchar(sid_v[i])) cands <- c(cands, file.path(ed, sprintf("%s_ect.npy", sid_v[i])))
          if (nzchar(cat_v[i])) {
            if (pid_v[i] > 0L) cands <- c(cands, file.path(ed, sprintf("%s_p%d_leaf%d_ect.npy", cat_v[i], pid_v[i], lid_v[i])))
            cands <- c(cands, file.path(ed, sprintf("%s_p0_leaf%d_ect.npy", cat_v[i], lid_v[i])), file.path(ed, sprintf("%s_leaf%d_ect.npy", cat_v[i], lid_v[i])))
          }
        }
        for (cp in unique(cands)) if (file.exists(cp)) {
          mt <- read_numpy_ect_r(cp); if (!is.null(mt)) { cp_o[k] <- cp; nr_o[k] <- nrow(mt); nc_o[k] <- ncol(mt); break }
        }
      }
      list(idx = idx_vec, cp = cp_o, nr = nr_o, nc = nc_o)
    })
    for (pr in pr_res) if (length(pr$idx) > 0L) cp_vec[pr$idx] <- pr$cp
    nr_hit <- unlist(lapply(pr_res, `[[`, "nr"), use.names = FALSE); nc_hit <- unlist(lapply(pr_res, `[[`, "nc"), use.names = FALSE)
    ok_d <- nr_hit > 0L & nc_hit > 0L
    if (any(ok_d)) { target_nr <- as.integer(stats::median(nr_hit[ok_d])); target_nc <- as.integer(stats::median(nc_hit[ok_d])) }
  }
  m_dim <- as.integer(target_nr * (floor(target_nc / 2L) + 1L))
  wk_res <- run_pl(chunks, function(idx_vec) {
    m <- length(idx_vec); em_sub <- matrix(NA_real_, nrow = m, ncol = m_dim); sv_sub <- vector("list", m)
    comp_s <- rep(NA_real_, m); lsym_s <- rep(NA_real_, m); basym_s <- rep(NA_real_, m); val_s <- logical(m)
    for (k in seq_len(m)) {
      i <- idx_vec[k]; mat_i <- NULL; coo_i <- NULL
      if (has_coos) { sk <- if (nzchar(sid_v[i])) sid_v[i] else if (!is.null(rn_df)) rn_df[i] else NULL; coo_i <- if (!is.null(sk) && !is.null(coo_nms) && (sk %in% coo_nms)) contours_list[[sk]] else if (i <= length(contours_list)) contours_list[[i]] else NULL }
      if (!is_nj_v[i] && !is.null(coo_i)) mat_i <- compute_smooth_unified_ect_r(coo_i, num_thresh = target_nr, num_dirs = target_nc)
      if (is.null(mat_i) && nzchar(cp_vec[i])) mat_i <- normalize_ect_matrix_to_unified_sublevel_r(read_numpy_ect_r(cp_vec[i]), target_nr = target_nr, target_nc = target_nc, coo = if (!is_nj_v[i]) coo_i else NULL)
      if (is.null(mat_i) && !is.null(coo_i)) mat_i <- compute_smooth_unified_ect_r(coo_i, num_thresh = target_nr, num_dirs = target_nc)
      if (!is.null(mat_i)) {
        s_res <- .summarize_and_symmetrize_ect_matrix(.resample_ect_directions_r(mat_i, target_nr = target_nr, target_nc = target_nc))
        if (!is.null(s_res)) {
          sv <- as.numeric(s_res$sym_vec); sv[!is.finite(sv)] <- 0.0; em_sub[k, ] <- sv; sv_sub[[k]] <- sv
          comp_s[k] <- s_res$lobe_complexity; basym_s[k] <- s_res$bilateral_asym
          lsym_s[k] <- round(max(0.0, min(1.0, 1.0 - as.numeric(s_res$bilateral_asym))), 5); val_s[k] <- TRUE
        }
      }
    }
    list(em = em_sub, sv = sv_sub, comp = comp_s, lsym = lsym_s, basym = basym_s, val = val_s)
  })
  ect_mat <- do.call(rbind, lapply(wk_res, `[[`, "em")); storage.mode(ect_mat) <- "double"
  if (has_df) {
    rn <- if ("shape_id" %in% names(fac_df)) as.character(fac_df$shape_id) else rn_df
    if (!is.null(rn) && length(rn) == n_leaves) rownames(ect_mat) <- rn
  }
  list(ect_mat = ect_mat, complexity = unlist(lapply(wk_res, `[[`, "comp"), use.names = FALSE),
    lobe_sym = unlist(lapply(wk_res, `[[`, "lsym"), use.names = FALSE),
    bilateral_asym = unlist(lapply(wk_res, `[[`, "basym"), use.names = FALSE),
    valid = unlist(lapply(wk_res, `[[`, "val"), use.names = FALSE), ect_sym_mats = list(),
    sym_vecs = unlist(lapply(wk_res, `[[`, "sv"), recursive = FALSE, use.names = FALSE), ect_sym_dim = m_dim)
}

fit_and_project_otu_ect_pca <- function(leaf_ect_mat, leaf_df, specimen_df, active_otu_mask = NULL) {
  .step03_ect_traits_ensure_deps()
  n_leaf <- if (is.data.frame(leaf_df)) nrow(leaf_df) else 0L
  n_spec <- if (is.data.frame(specimen_df)) nrow(specimen_df) else 0L
  ect_src_list <- is.list(leaf_ect_mat) && !is.data.frame(leaf_ect_mat)
  ect_m <- if (ect_src_list) as.matrix(leaf_ect_mat$ect_mat) else as.matrix(leaf_ect_mat)
  storage.mode(ect_m) <- "double"; m_dim <- ncol(ect_m)

  leaf_valid <- if (ect_src_list && !is.null(leaf_ect_mat$valid) && length(leaf_ect_mat$valid) == n_leaf) {
    !is.na(leaf_ect_mat$valid) & as.logical(leaf_ect_mat$valid)
  } else if (n_leaf > 0L && nrow(ect_m) == n_leaf && m_dim > 0L) rowSums(is.finite(ect_m)) > 0L else rep(FALSE, n_leaf)

  leaf_comp <- if (ect_src_list && !is.null(leaf_ect_mat$complexity) && length(leaf_ect_mat$complexity) == n_leaf) {
    as.numeric(leaf_ect_mat$complexity)
  } else if ("ect_lobe_complexity" %in% names(leaf_df)) suppressWarnings(as.numeric(leaf_df$ect_lobe_complexity)) else rep(NA_real_, n_leaf)
  miss_lc <- leaf_valid & !is.finite(leaf_comp)
  if (any(miss_lc) && nrow(ect_m) == n_leaf && m_dim > 0L) leaf_comp[miss_lc] <- round(rowMeans(abs(ect_m[miss_lc, , drop = FALSE]), na.rm = TRUE), 4)
  leaf_lsym <- if (ect_src_list && !is.null(leaf_ect_mat$lobe_sym) && length(leaf_ect_mat$lobe_sym) == n_leaf) {
    as.numeric(leaf_ect_mat$lobe_sym)
  } else if ("ect_lobe_symmetry" %in% names(leaf_df)) {
    suppressWarnings(as.numeric(leaf_df$ect_lobe_symmetry))
  } else if ("ect_bilateral_asym" %in% names(leaf_df)) {
    ba <- suppressWarnings(as.numeric(leaf_df$ect_bilateral_asym)); ifelse(is.finite(ba), round(pmax(0.0, pmin(1.0, 1.0 - ba)), 5), NA_real_)
  } else rep(NA_real_, n_leaf)
  leaf_basym <- if (ect_src_list && !is.null(leaf_ect_mat$bilateral_asym) && length(leaf_ect_mat$bilateral_asym) == n_leaf) {
    as.numeric(leaf_ect_mat$bilateral_asym)
  } else if ("ect_bilateral_asym" %in% names(leaf_df)) suppressWarnings(as.numeric(leaf_df$ect_bilateral_asym)) else ifelse(is.finite(leaf_lsym), round(pmax(0.0, pmin(1.0, 1.0 - leaf_lsym)), 5), NA_real_)

  for (col in c("ECT_PC1", "ECT_PC2", "ECT_PC3", "ect_lobe_complexity", "ect_lobe_symmetry")) {
    specimen_df[[col]] <- rep(NA_real_, n_spec); leaf_df[[col]] <- rep(NA_real_, n_leaf)
  }
  leaf_df$ect_lobe_complexity <- ifelse(leaf_valid, leaf_comp, NA_real_)
  leaf_df$ect_lobe_symmetry <- ifelse(leaf_valid, leaf_lsym, NA_real_)
  if (any(is.finite(leaf_basym)) || ("ect_bilateral_asym" %in% names(leaf_df))) leaf_df$ect_bilateral_asym <- ifelse(leaf_valid, leaf_basym, NA_real_)
  if (ect_src_list) {
    if (!is.null(leaf_ect_mat$sym_vecs)) attr(leaf_df, "ect_sym_vecs") <- leaf_ect_mat$sym_vecs
    if (!is.null(leaf_ect_mat$ect_sym_mats) && length(leaf_ect_mat$ect_sym_mats) > 0L) attr(leaf_df, "ect_sym_mats") <- leaf_ect_mat$ect_sym_mats
    if (!is.null(leaf_ect_mat$ect_sym_dim)) attr(leaf_df, "ect_sym_dim") <- leaf_ect_mat$ect_sym_dim
  } else if (m_dim > 0L) attr(leaf_df, "ect_sym_dim") <- as.integer(m_dim)

  otu_ect_mat <- matrix(NA_real_, nrow = n_spec, ncol = max(0L, m_dim)); storage.mode(otu_ect_mat) <- "double"
  otu_valid <- rep(FALSE, n_spec)
  if (n_spec == 0L || n_leaf == 0L || m_dim == 0L) {
    attr(specimen_df, "ect_otu_projected") <- TRUE
    return(list(specimen_df = specimen_df, leaf_df = leaf_df, otu_ect_mat = otu_ect_mat, otu_valid = otu_valid, loadings = matrix(0.0, nrow = max(0L, m_dim), ncol = 0L), center = numeric(max(0L, m_dim))))
  }
  grp_l <- split(seq_len(n_leaf), .step03_composite_keys(leaf_df)); s_keys <- .step03_composite_keys(specimen_df)
  has_lz_col <- "leaf_zone" %in% names(leaf_df)
  lz_l <- if (has_lz_col) tolower(trimws(as.character(leaf_df$leaf_zone))) else rep("basal", n_leaf)
  lz_l[is.na(lz_l) | !(lz_l %in% c("basal", "cauline"))] <- "basal"
  mts_s <- if ("morph_tier_source" %in% names(specimen_df)) trimws(as.character(specimen_df$morph_tier_source)) else rep(NA_character_, n_spec)
  is_basal_otu <- is.na(mts_s) | !nzchar(mts_s) | (mts_s == "Basal_Rosette")
  out_l <- if ("is_contour_outlier" %in% names(leaf_df)) (!is.na(leaf_df$is_contour_outlier) & as.logical(leaf_df$is_contour_outlier)) else rep(FALSE, n_leaf)
  typ_l <- if ("is_type_specimen" %in% names(leaf_df)) (!is.na(leaf_df$is_type_specimen) & as.logical(leaf_df$is_type_specimen)) else rep(FALSE, n_leaf)
  clean_l <- (!out_l) | typ_l
  otu_chunk_fn <- function(s_idx) {
    ms <- length(s_idx); em_s <- matrix(NA_real_, nrow = ms, ncol = m_dim); ov_s <- logical(ms); cp_s <- rep(NA_real_, ms); ls_s <- rep(NA_real_, ms)
    for (k in seq_len(ms)) {
      i <- s_idx[k]; idx_all <- grp_l[[s_keys[i]]]; if (is.null(idx_all) || length(idx_all) == 0L) next
      idx_val <- idx_all[leaf_valid[idx_all]]; if (length(idx_val) == 0L) next
      if (any(clean_l[idx_val])) idx_val <- idx_val[clean_l[idx_val]]
      if (has_lz_col) { bas_v <- idx_val[lz_l[idx_val] == "basal"]; if (length(bas_v) == 0L) next; use_idx <- bas_v } else { if (!is_basal_otu[i]) next; use_idx <- idx_val }
      med_v <- .col_medians_fast(ect_m[use_idx, , drop = FALSE]); if (!any(is.finite(med_v))) next
      med_v[!is.finite(med_v)] <- 0.0; em_s[k, ] <- med_v; ov_s[k] <- TRUE
      mc_v <- .med_scalar_fast(leaf_comp[use_idx]); ml_v <- .med_scalar_fast(leaf_lsym[use_idx])
      cp_s[k] <- if (is.finite(mc_v)) round(mc_v, 4) else round(mean(abs(med_v)), 4)
      ls_s[k] <- if (is.finite(ml_v)) round(ml_v, 5) else NA_real_
    }
    list(em = em_s, ov = ov_s, cp = cp_s, ls = ls_s)
  }
  n_w_o <- if (n_spec >= 64L && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(64L, ceiling(n_spec / 64L)) else 1L
  if (n_w_o > 1L && exists("plantmatics_par_lapply", mode = "function")) {
    o_res <- plantmatics_par_lapply(parallel::splitIndices(n_spec, min(n_spec, n_w_o)), otu_chunk_fn, mc.cores = n_w_o)
    otu_ect_mat <- do.call(rbind, lapply(o_res, `[[`, "em")); storage.mode(otu_ect_mat) <- "double"
    otu_valid <- unlist(lapply(o_res, `[[`, "ov"), use.names = FALSE)
    otu_comp <- unlist(lapply(o_res, `[[`, "cp"), use.names = FALSE); otu_lsym <- unlist(lapply(o_res, `[[`, "ls"), use.names = FALSE)
  } else {
    o1 <- otu_chunk_fn(seq_len(n_spec)); otu_ect_mat <- o1$em; otu_valid <- o1$ov; otu_comp <- o1$cp; otu_lsym <- o1$ls
  }
  specimen_df$ect_lobe_complexity <- otu_comp; specimen_df$ect_lobe_symmetry <- otu_lsym
  act_mask <- if (!is.null(active_otu_mask) && length(active_otu_mask) == n_spec) (!is.na(active_otu_mask) & as.logical(active_otu_mask)) else rep(TRUE, n_spec)
  det_tier <- if ("determiner_tier" %in% names(specimen_df)) tolower(trimws(as.character(specimen_df$determiner_tier))) else rep("", n_spec)
  is_bronze <- !is.na(det_tier) & (det_tier == "tier_3_bronze")
  auth_w <- if ("authority_weight" %in% names(specimen_df)) { aw <- suppressWarnings(as.numeric(specimen_df$authority_weight)); aw[!is.finite(aw) | aw < 0.0] <- 0.0; aw } else ifelse(is_bronze, 0.0, 1.0)
  spat_w <- if ("spatial_balance_weight" %in% names(specimen_df)) { sw <- suppressWarnings(as.numeric(specimen_df$spatial_balance_weight)); sw[!is.finite(sw) | sw <= 0.0] <- 1.0; sw } else rep(1.0, n_spec)

  w_eff <- auth_w * spat_w; w_eff[!(otu_valid & is_basal_otu & act_mask)] <- 0.0
  non_bronze_elig <- otu_valid & is_basal_otu & act_mask & !is_bronze & (w_eff > 0.0)
  if (sum(non_bronze_elig) >= 2L) {
    w_eff[is_bronze] <- 0.0; fit_idx <- which(non_bronze_elig)
  } else {
    promo_elig <- otu_valid & is_basal_otu & act_mask & (w_eff > 0.0)
    if (sum(promo_elig) >= 2L) fit_idx <- which(promo_elig) else {
      fit_idx <- which(otu_valid & is_basal_otu); if (length(fit_idx) < 2L) fit_idx <- which(otu_valid)
      w_eff[fit_idx] <- ifelse(auth_w[fit_idx] > 0.0, auth_w[fit_idx] * spat_w[fit_idx], spat_w[fit_idx])
    }
  }

  loadings <- matrix(0.0, nrow = m_dim, ncol = 0L)
  mu_full <- if (any(otu_valid)) colMeans(otu_ect_mat[otu_valid, , drop = FALSE], na.rm = TRUE) else numeric(m_dim)
  for (ec in paste0("ECT_PC", seq_len(8L))) {
    if (!(ec %in% names(specimen_df))) specimen_df[[ec]] <- NA_real_
    if (!(ec %in% names(leaf_df))) leaf_df[[ec]] <- NA_real_
  }
  if (length(fit_idx) >= 2L) {
    X_fit <- otu_ect_mat[fit_idx, , drop = FALSE]
    w_fit <- w_eff[fit_idx]; if (sum(w_fit, na.rm = TRUE) <= 1e-12) w_fit <- rep(1.0, length(fit_idx))
    w_norm <- w_fit / sum(w_fit); mu_full <- as.numeric(crossprod(w_norm, X_fit))
    col_v <- colSums(sweep(X_fit, 2L, colMeans(X_fit), "-")^2) / max(1L, nrow(X_fit) - 1L)
    act_c <- which(is.finite(col_v) & col_v > 1e-10)
    if (length(act_c) >= 1L) {
      mu_act <- mu_full[act_c]
      Z_fit <- sweep(sweep(X_fit[, act_c, drop = FALSE], 2L, mu_act, "-"), 1L, sqrt(w_norm), "*")
      svd_e <- .fast_truncated_right_svd_r(Z_fit, k_req = min(8L, nrow(Z_fit), ncol(Z_fit)))
      if (!is.null(svd_e) && !is.null(svd_e$v) && ncol(svd_e$v) >= 1L) {
        v_mat <- svd_e$v; otu_v_idx <- which(otu_valid)
        sc_otu <- sweep(otu_ect_mat[otu_v_idx, act_c, drop = FALSE], 2L, mu_act, "-") %*% v_mat
        sc_f1 <- sc_otu[match(fit_idx, otu_v_idx), 1L]
        tg_f <- resolve_ect_pc1_sign_target_r(specimen_df, fit_idx, fallback_vec = otu_comp)
        if (!is.null(tg_f) && sum(is.finite(sc_f1) & is.finite(tg_f)) >= 3L && stats::sd(sc_f1, na.rm = TRUE) > 1e-10) {
          r_sg <- suppressWarnings(stats::cor(sc_f1, tg_f, use = "complete.obs"))
          if (is.finite(r_sg) && r_sg < 0.0) { v_mat[, 1L] <- -v_mat[, 1L]; sc_otu[, 1L] <- -sc_otu[, 1L] }
        }
        loadings <- matrix(0.0, nrow = m_dim, ncol = ncol(v_mat)); loadings[act_c, ] <- v_mat
        colnames(loadings) <- paste0("ECT_PC", seq_len(ncol(v_mat)))
        for (ek in seq_len(8L)) {
          specimen_df[[paste0("ECT_PC", ek)]][otu_v_idx] <- if (ncol(sc_otu) >= ek) round(sc_otu[, ek], 6) else 0.0
        }
        lv_idx <- which(leaf_valid)
        if (length(lv_idx) > 0L) {
          X_lv <- ect_m[lv_idx, act_c, drop = FALSE]; X_lv[!is.finite(X_lv)] <- 0.0
          sc_lv <- sweep(X_lv, 2L, mu_act, "-") %*% v_mat
          for (ek in seq_len(8L)) {
            leaf_df[[paste0("ECT_PC", ek)]][lv_idx] <- if (ncol(sc_lv) >= ek) round(sc_lv[, ek], 6) else 0.0
          }
        }
        denom_w <- max(1e-8, 1.0 - sum(w_norm^2))
        var_exp <- round(((svd_e$d^2) / denom_w) / max(sum(colSums(Z_fit^2, na.rm = TRUE)) / denom_w, 1e-12) * 100.0, 2)
        attr(specimen_df, "ect_basal_var_exp") <- var_exp; attr(leaf_df, "ect_basal_var_exp") <- var_exp
      }
    }
  }
  if (ncol(loadings) == 0L) {
    ect8_cols <- paste0("ECT_PC", seq_len(8L))
    if (any(otu_valid)) specimen_df[otu_valid, ect8_cols] <- 0.0
    if (any(leaf_valid)) leaf_df[leaf_valid, ect8_cols] <- 0.0
  }
  attr(specimen_df, "ect_otu_projected") <- TRUE
  list(specimen_df = specimen_df, leaf_df = leaf_df, otu_ect_mat = otu_ect_mat, otu_valid = otu_valid, loadings = loadings, center = mu_full)
}

aggregate_step02_traits_by_otu <- function(leaf_df, grp_indices, prim_zones, cal_flags) {
  .step03_ect_traits_ensure_deps()
  n_g <- length(grp_indices)
  arch_cols <- if (exists("STEP03_LEAF_ARCH_MED_COLS")) STEP03_LEAF_ARCH_MED_COLS else c(
    "base_angle_deg", "apex_angle_deg", "lamina_curvature", "basal_cordate_index",
    "margin_serration_index", "margin_tooth_acuteness", "terminal_lobe_area_frac")
  adax_phot_cols <- setdiff(discover_step03_photometry_cols(leaf_df), c("basal_zone_cie_l_delta", "abaxial_cie_l_sheet_delta"))
  make_empty <- function(m) {
    d <- data.frame(row.names = seq_len(m))
    for (ac in arch_cols) d[[ac]] <- rep(NA_real_, m)
    d$lamina_trace_length_mm <- rep(NA_real_, m); d$abaxial_leaf_fraction <- rep(NA_real_, m)
    d$is_abaxial_pressed_leaf <- rep(FALSE, m); d$abaxial_cie_l_sheet_delta <- rep(NA_real_, m); d$basal_zone_cie_l_delta <- rep(NA_real_, m)
    for (pc in adax_phot_cols) d[[pc]] <- rep(NA_real_, m)
    d
  }
  if (n_g == 0L || is.null(leaf_df) || nrow(leaf_df) == 0L) return(make_empty(n_g))
  n_l <- nrow(leaf_df); has_lz <- "leaf_zone" %in% colnames(leaf_df)
  lz_all <- if (has_lz) tolower(trimws(as.character(leaf_df$leaf_zone))) else rep("basal", n_l)
  prim_z <- if (is.null(prim_zones)) rep("basal", n_g) else tolower(trimws(as.character(rep_len(prim_zones, n_g))))
  cal_f <- if (is.null(cal_flags)) rep(FALSE, n_g) else (!is.na(rep_len(cal_flags, n_g)) & as.logical(rep_len(cal_flags, n_g)))
  pull_v <- function(cn) if (cn %in% names(leaf_df)) suppressWarnings(as.numeric(leaf_df[[cn]])) else NULL
  med4 <- function(x) { m <- .med_scalar_fast(x); if (is.finite(m)) round(m, 4) else NA_real_ }
  arch_vecs <- stats::setNames(lapply(arch_cols, pull_v), arch_cols); trace_v <- pull_v("lamina_trace_length_mm")
  abax_all <- .step03_parse_abaxial_vec(if ("is_abaxial_pressed_leaf" %in% names(leaf_df)) leaf_df$is_abaxial_pressed_leaf else NULL, n_l)
  abax_l_v <- pull_v("abaxial_cie_l_sheet_delta"); basal_l_v <- pull_v("basal_zone_cie_l_delta"); blade_lsd_v <- pull_v("blade_cie_l_sheet_delta")
  adax_vecs <- stats::setNames(lapply(adax_phot_cols, pull_v), adax_phot_cols)

  agg_tr_chunk <- function(g_sub) {
    d <- make_empty(length(g_sub))
    for (k in seq_along(g_sub)) {
      g <- g_sub[k]; idx <- grp_indices[[g]]; if (length(idx) == 0L) next
      p_idx <- if ((prim_z[g] %in% c("basal", "basal_rosette")) && has_lz) {
        b_sub <- idx[!is.na(lz_all[idx]) & lz_all[idx] == "basal"]; if (length(b_sub) > 0L) b_sub else idx
      } else idx
      for (ac in arch_cols) if (!is.null(arch_vecs[[ac]])) d[[ac]][k] <- med4(arch_vecs[[ac]][p_idx])
      if (isTRUE(cal_f[g]) && !is.null(trace_v)) {
        tf <- trace_v[p_idx]; tf <- tf[is.finite(tf)]
        if (length(tf) > 0L) d$lamina_trace_length_mm[k] <- round(as.numeric(stats::quantile(tf, probs = 0.75, type = 7, names = FALSE)), 4)
      }
      abax <- abax_all[p_idx]; d$abaxial_leaf_fraction[k] <- round(mean(abax), 4); d$is_abaxial_pressed_leaf[k] <- isTRUE(any(abax))
      if (!is.null(abax_l_v)) { v_ab <- med4(abax_l_v[p_idx[abax]]); d$abaxial_cie_l_sheet_delta[k] <- if (is.finite(v_ab)) v_ab else med4(abax_l_v[p_idx]) }
      if (!is.finite(d$abaxial_cie_l_sheet_delta[k]) && any(abax) && !is.null(blade_lsd_v)) d$abaxial_cie_l_sheet_delta[k] <- med4(blade_lsd_v[p_idx[abax]])
      if (!is.null(basal_l_v)) d$basal_zone_cie_l_delta[k] <- med4(basal_l_v[p_idx])
      for (pc in adax_phot_cols) { pv <- adax_vecs[[pc]][p_idx]; v_ad <- med4(pv[!abax]); d[[pc]][k] <- if (is.finite(v_ad)) v_ad else med4(pv) }
    }
    d
  }
  n_w_t <- if (n_g >= 64L && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(64L, ceiling(n_g / 128L)) else 1L
  if (n_w_t > 1L && exists("plantmatics_par_lapply", mode = "function")) {
    out <- do.call(rbind, plantmatics_par_lapply(parallel::splitIndices(n_g, min(n_g, n_w_t)), agg_tr_chunk, mc.cores = n_w_t))
    rownames(out) <- as.character(seq_len(n_g)); out
  } else agg_tr_chunk(seq_len(n_g))
}
