# ==============================================================================
# Module: plantmatics/genomics/phylo/step06_sensitivity_and_regen_utils.R
# Project: Plantmatics | Affiliation: UNC-Chapel Hill Herbarium (NCU)
# Step 06 linkage-thinned figure-regeneration ordination parity and uniform-2x
# diploid ploidy-prior sensitivity audit (Mantel, Procrustes, sNMF CE, LORO-CV).
# Pure POSIX ERE; deterministic RNG restoration.
# ==============================================================================
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)

if (!exists("thin_dosage_one_snp_per_contig", mode = "function") && file.exists("plantmatics/genomics/phylo/step06_ld_and_triangulaR_utils.R")) source("plantmatics/genomics/phylo/step06_ld_and_triangulaR_utils.R")
if (!exists(".compute_allele_sharing_distance", mode = "function") && file.exists("plantmatics/genomics/phylo/step06_phylogenomics_utils.R")) source("plantmatics/genomics/phylo/step06_phylogenomics_utils.R")
if (!exists("select_admixture_k_cross_entropy", mode = "function") && file.exists("plantmatics/genomics/phylo/step06_model_selection.R")) source("plantmatics/genomics/phylo/step06_model_selection.R")

prepare_step06_regen_ordination_r <- function(pass_df, dos_mat, rep_dir, is_intra = FALSE) {
  n_row <- nrow(pass_df)
  dos_mat <- as.matrix(dos_mat); storage.mode(dos_mat) <- "numeric"
  locus_w <- .load_locus_weights_tsv(rep_dir, colnames(dos_mat))
  if (exists("thin_dosage_one_snp_per_contig", mode = "function")) {
    ld_res <- thin_dosage_one_snp_per_contig(dos_mat, locus_weights = locus_w)
    dos_mat <- ld_res$dos_mat; locus_w <- ld_res$locus_weights
  }
  is_out_row <- (if ("role_in_run" %in% names(pass_df)) (!is.na(pass_df$role_in_run) & tolower(as.character(pass_df$role_in_run)) == "outgroup") else rep(FALSE, n_row)) |
    (if ("species_standardized" %in% names(pass_df)) (!is.na(pass_df$species_standardized) & grepl("^Erechtites", as.character(pass_df$species_standardized), ignore.case = TRUE)) else rep(FALSE, n_row))
  is_intra_pol <- isTRUE(is_intra) && ("role_in_run" %in% names(pass_df)) && any(pass_df$role_in_run == "polarizing_sister", na.rm = TRUE)
  excl_ord <- is_out_row | (if (is_intra_pol) (!is.na(pass_df$role_in_run) & pass_df$role_in_run == "polarizing_sister") else rep(FALSE, n_row))
  ord_idx <- which(!excl_ord)
  if (length(ord_idx) < 3L) ord_idx <- seq_len(n_row)

  dist_res <- .compute_allele_sharing_distance(dos_mat, locus_weights = locus_w)
  d_mat <- if (is.list(dist_res)) dist_res$dist else dist_res
  d_ord <- d_mat[ord_idx, ord_idx, drop = FALSE]
  pco_fit <- stats::cmdscale(stats::as.dist(d_ord), k = min(8L, max(1L, length(ord_idx) - 1L)), eig = TRUE)
  eig_pos <- pmax(0.0, pco_fit$eig)
  eig_pct <- if (sum(eig_pos) > 0) 100.0 * eig_pos / sum(eig_pos) else rep(100.0 / max(1L, length(eig_pos)), max(2L, length(eig_pos)))
  pts_mat <- if (is.matrix(pco_fit$points)) pco_fit$points else matrix(0.0, nrow = length(ord_idx), ncol = 0L)
  pass_df$PCo1 <- 0.0; pass_df$PCo2 <- 0.0
  if (ncol(pts_mat) >= 1L) pass_df$PCo1[ord_idx] <- pts_mat[, 1L]
  if (ncol(pts_mat) >= 2L) pass_df$PCo2[ord_idx] <- pts_mat[, 2L]
  list(pass_df = pass_df, dos_mat = dos_mat, locus_w = locus_w, ord_idx = ord_idx, d_mat = d_mat, d_ord = d_ord, eig_pct = eig_pct)
}

.mantel_pearson_perm_r <- function(d1, d2, n_perm = 999L) {
  d1 <- as.matrix(d1); d2 <- as.matrix(d2); storage.mode(d1) <- "numeric"; storage.mode(d2) <- "numeric"
  n <- nrow(d1)
  if (is.null(n) || n < 2L || ncol(d1) != n || nrow(d2) != n || ncol(d2) != n) return(list(r = NA_real_, p = NA_real_))
  ut <- upper.tri(d1); v1 <- as.numeric(d1[ut]); v2 <- as.numeric(d2[ut]); ok <- is.finite(v1) & is.finite(v2)
  if (sum(ok) < 2L) return(list(r = NA_real_, p = NA_real_))
  sd1 <- stats::sd(v1[ok]); sd2 <- stats::sd(v2[ok])
  if (!is.finite(sd1) || !is.finite(sd2) || sd1 <= 1e-12 || sd2 <= 1e-12) {
    if (max(abs(v1[ok] - v2[ok])) <= 1e-12 && any(v1[ok] > 0.0)) return(list(r = 1.0, p = NA_real_))
    return(list(r = NA_real_, p = NA_real_))
  }
  r_obs <- suppressWarnings(stats::cor(v1[ok], v2[ok]))
  if (!is.finite(r_obs)) return(list(r = NA_real_, p = NA_real_))
  n_p <- max(1L, as.integer(n_perm))
  if (n < 4L) return(list(r = as.numeric(r_obs), p = NA_real_))
  ge <- 0L
  if (all(ok)) {
    d2_sym <- 0.5 * (d2 + t(d2)); v2_s <- as.numeric(d2_sym[ut])
    z1 <- (v1 - mean(v1)) / sqrt(sum((v1 - mean(v1))^2))
    d2_z <- (d2_sym - mean(v2_s)) / sqrt(sum((v2_s - mean(v2_s))^2))
    for (b in seq_len(n_p)) { perm <- sample.int(n); if (sum(z1 * d2_z[perm, perm][ut]) >= r_obs - 1e-12) ge <- ge + 1L }
  } else {
    for (b in seq_len(n_p)) {
      perm <- sample.int(n); rp <- suppressWarnings(stats::cor(v1, d2[perm, perm][ut], use = "complete.obs"))
      if (is.finite(rp) && rp >= r_obs - 1e-12) ge <- ge + 1L
    }
  }
  list(r = as.numeric(r_obs), p = (1.0 + as.numeric(ge)) / (as.numeric(n_p) + 1.0))
}

.procrustes_pcoa2d_perm_r <- function(d1, d2, n_perm = 999L) {
  n <- nrow(d1)
  if (is.null(n) || n < 4L || nrow(d2) != n) return(list(r = NA_real_, p = NA_real_))
  k_pr <- min(2L, max(1L, n - 1L))
  X1 <- tryCatch(stats::cmdscale(stats::as.dist(d1), k = k_pr), error = function(e) NULL)
  X2 <- tryCatch(stats::cmdscale(stats::as.dist(d2), k = k_pr), error = function(e) NULL)
  if (!is.matrix(X1) || !is.matrix(X2) || ncol(X1) < 2L || ncol(X2) < 2L || nrow(X1) < 4L) return(list(r = NA_real_, p = NA_real_))
  X1 <- X1[, 1:2, drop = FALSE]; X2 <- X2[, 1:2, drop = FALSE]
  if (requireNamespace("vegan", quietly = TRUE)) {
    pr <- tryCatch(suppressMessages(suppressWarnings(vegan::protest(X1, X2, permutations = as.integer(n_perm)))), error = function(e) NULL)
    if (!is.null(pr) && is.finite(pr$t0)) {
      return(list(r = min(1.0, max(0.0, as.numeric(pr$t0))), p = if (is.finite(pr$signif)) as.numeric(pr$signif) else NA_real_))
    }
  }
  A <- scale(X1, center = TRUE, scale = FALSE); B <- scale(X2, center = TRUE, scale = FALSE)
  nA <- sqrt(sum(A * A)); nB <- sqrt(sum(B * B))
  if (!is.finite(nA) || !is.finite(nB) || nA <= 1e-12 || nB <= 1e-12) return(list(r = NA_real_, p = NA_real_))
  A <- A / nA; B <- B / nB; t0 <- min(1.0, max(0.0, sum(svd(crossprod(A, B), nu = 0L, nv = 0L)$d)))
  n_p <- max(1L, as.integer(n_perm)); ge <- 0L
  for (b in seq_len(n_p)) {
    tp <- sum(svd(crossprod(A, B[sample.int(n), , drop = FALSE]), nu = 0L, nv = 0L)$d)
    if (is.finite(tp) && tp >= t0 - 1e-12) ge <- ge + 1L
  }
  list(r = as.numeric(t0), p = (1.0 + as.numeric(ge)) / (as.numeric(n_p) + 1.0))
}

.project_dosage_uniform_diploid_r <- function(dos_mat) {
  X <- as.matrix(dos_mat); storage.mode(X) <- "numeric"
  if (nrow(X) == 0L || ncol(X) == 0L) return(list(dos_2x = X, max_shift = 0.0))
  fin <- is.finite(X)
  p_j <- colMeans(X, na.rm = TRUE); p_j[!is.finite(p_j)] <- 0.5; p_j <- pmin(0.99, pmax(0.01, p_j))
  n_eff <- 20.0; eps <- 0.005; e0 <- eps; e1 <- 0.5; e2 <- 1.0 - eps
  d_cl <- X; d_cl[!fin] <- 0.5; d_cl[] <- pmin(1.0, pmax(0.0, d_cl))
  k_a <- n_eff * d_cl; k_r <- n_eff * (1.0 - d_cl)
  lp0 <- sweep(k_a * log(e0) + k_r * log(1.0 - e0), 2L, 2.0 * log(1.0 - p_j), "+")
  lp1 <- sweep(k_a * log(e1) + k_r * log(1.0 - e1), 2L, log(2.0 * p_j * (1.0 - p_j)), "+")
  lp2 <- sweep(k_a * log(e2) + k_r * log(1.0 - e2), 2L, 2.0 * log(p_j), "+")
  m_lp <- pmax(lp0, lp1, lp2)
  w0 <- exp(lp0 - m_lp); w1 <- exp(lp1 - m_lp); w2 <- exp(lp2 - m_lp)
  dos_2x <- (0.5 * w1 + w2) / (w0 + w1 + w2)
  dos_2x[!fin] <- NA_real_; dimnames(dos_2x) <- dimnames(X)
  fin_both <- fin & is.finite(dos_2x)
  max_shift <- if (any(fin_both)) max(abs(dos_2x[fin_both] - X[fin_both])) else 0.0
  list(dos_2x = dos_2x, max_shift = as.numeric(max_shift))
}

.eval_loro_uniform_2x_r <- function(pass_df, d_ord_2x, ord_idx) {
  n_row <- nrow(pass_df)
  is_holdout <- .is_step06_concept_or_heterotypic_holdout(pass_df)
  is_not_qry <- if ("is_putative_novel_or_hybrid_query" %in% names(pass_df)) (is.na(pass_df$is_putative_novel_or_hybrid_query) | as.integer(pass_df$is_putative_novel_or_hybrid_query) == 0L) else rep(TRUE, n_row)
  sp_v <- if ("species_standardized" %in% names(pass_df)) as.character(pass_df$species_standardized) else rep(NA_character_, n_row)
  ref_idx <- which(is_not_qry & !is_holdout & (seq_len(n_row) %in% ord_idx) & !is.na(sp_v) & nzchar(sp_v))
  y_ref <- sp_v[ref_idx]; K_ref <- length(unique(y_ref[!is.na(y_ref) & nzchar(y_ref)]))
  if (K_ref < 2L || length(ref_idx) < 4L) return(NA_real_)
  rep_ids <- if ("replicate_pair_id" %in% names(pass_df)) as.character(pass_df$replicate_pair_id) else rep(NA_character_, n_row)
  eval_ri <- function(ri) {
    i_global <- ref_idx[ri]; rep_i <- rep_ids[i_global]
    hold_mask <- if (!is.na(rep_i) && nzchar(rep_i)) (!is.na(rep_ids[ref_idx]) & rep_ids[ref_idx] == rep_i) else (seq_along(ref_idx) == ri)
    tr_sub <- which(!hold_mask); tr_idx <- match(ref_idx[tr_sub], ord_idx); te_idx <- match(i_global, ord_idx)
    if (length(tr_sub) < 3L || any(is.na(tr_idx)) || is.na(te_idx)) return(NA_character_)
    y_tr <- y_ref[tr_sub]; k_tr <- length(unique(y_tr[!is.na(y_tr) & nzchar(y_tr)]))
    if (k_tr < 2L || sum(y_tr == y_ref[ri], na.rm = TRUE) < 1L) return(NA_character_)
    k_fold <- min(max(1L, k_tr - 1L), 5L, max(1L, length(tr_idx) - k_tr), max(1L, length(tr_idx) - 1L))
    oos_cv <- .project_pcoa_gower_oos(d_ord_2x[tr_idx, tr_idx, drop = FALSE], d_ord_2x[te_idx, tr_idx, drop = FALSE], k_max = k_fold)
    if (ncol(oos_cv$X_train) < 1L) return(NA_character_)
    as.character(.fit_shrinkage_dapc(oos_cv$X_train, y_tr, oos_cv$X_test, temperature = 1.0)$pred[1L])
  }
  nw_lr <- if (length(ref_idx) >= 8L && exists("plantmatics_par_lapply", mode = "function") && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(64L, length(ref_idx)) else 1L
  raw_out <- if (nw_lr > 1L) plantmatics_par_lapply(seq_along(ref_idx), eval_ri, mc.cores = nw_lr) else lapply(seq_along(ref_idx), eval_ri)
  oof_pred <- vapply(raw_out, function(x) if (length(x) == 1L) as.character(x) else NA_character_, character(1L))
  valid_oof <- !is.na(oof_pred)
  if (any(valid_oof)) mean(oof_pred[valid_oof] == y_ref[valid_oof], na.rm = TRUE) else NA_real_
}

evaluate_uniform_diploid_sensitivity_r <- function(
  pass_df, dos_mat_thinned, d_ord_mixed, ord_idx, locus_w,
  best_k_mixed, ce_min_mixed, loro_acc_mixed, parsed_dir, out_dir, tables_dir = ""
) {
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  old_seed <- if (had_seed) get(".Random.seed", envir = .GlobalEnv, inherits = FALSE) else NULL
  on.exit({
    if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  set.seed(202611L)

  has_role <- "role_in_run" %in% names(pass_df)
  nonq_sp <- if ("species_standardized" %in% names(pass_df)) {
    nq_m <- if ("is_putative_novel_or_hybrid_query" %in% names(pass_df)) (is.na(pass_df$is_putative_novel_or_hybrid_query) | as.integer(pass_df$is_putative_novel_or_hybrid_query) == 0L) else rep(TRUE, nrow(pass_df))
    unique(trimws(as.character(pass_df$species_standardized[nq_m & (seq_len(nrow(pass_df)) %in% ord_idx)])))
  } else character(0)
  nonq_sp <- nonq_sp[!is.na(nonq_sp) & nzchar(nonq_sp)]
  cohort_scope <- if (has_role && any(pass_df$role_in_run == "polarizing_sister", na.rm = TRUE)) "intraspecific_clean" else if (length(nonq_sp) >= 3L) "genus_wide" else if (has_role && any(pass_df$role_in_run == "focal", na.rm = TRUE)) "complex_triage" else "genus_wide"
  n_non2x <- if ("inferred_cytotype" %in% names(pass_df)) as.integer(sum(tolower(trimws(as.character(pass_df$inferred_cytotype))) %in% c("3x", "4x", "6x", "8x"), na.rm = TRUE)) else 0L

  proj_2x <- .project_dosage_uniform_diploid_r(dos_mat_thinned)
  dos_2x <- proj_2x$dos_2x
  d_res_2x <- .compute_allele_sharing_distance(dos_2x, locus_weights = locus_w)
  d_mat_2x <- if (is.list(d_res_2x)) d_res_2x$dist else d_res_2x
  d_ord_2x <- d_mat_2x[ord_idx, ord_idx, drop = FALSE]

  mant_res <- .mantel_pearson_perm_r(d_ord_mixed, d_ord_2x, n_perm = 999L)
  proc_res <- .procrustes_pcoa2d_perm_r(d_ord_mixed, d_ord_2x, n_perm = 999L)
  ce_2x <- select_admixture_k_cross_entropy(
    dos_2x[ord_idx, , drop = FALSE], d_mat = d_ord_2x,
    k_max = min(8L, max(1L, length(ord_idx) - 1L)), n_folds = 5L, seed = 202611L, locus_weights = locus_w
  )
  loro_2x <- .eval_loro_uniform_2x_r(pass_df, d_ord_2x, ord_idx)

  ce_mix_v <- if (length(ce_min_mixed) > 0L && is.finite(ce_min_mixed[1L])) round(as.numeric(ce_min_mixed[1L]), 6) else NA_real_
  ce_2x_v <- if (length(ce_2x$selected_k_cross_entropy) > 0L && is.finite(ce_2x$selected_k_cross_entropy[1L])) round(as.numeric(ce_2x$selected_k_cross_entropy[1L]), 6) else NA_real_
  la_mix_v <- if (length(loro_acc_mixed) > 0L && is.finite(loro_acc_mixed[1L])) round(as.numeric(loro_acc_mixed[1L]), 4) else NA_real_
  la_2x_v <- if (is.finite(loro_2x)) round(as.numeric(loro_2x), 4) else NA_real_

  sens_df <- data.frame(
    cohort_scope = as.character(cohort_scope), n_libraries_pass = as.integer(nrow(pass_df)),
    n_individuals_ord = as.integer(length(ord_idx)), n_thinned_snps = as.integer(ncol(dos_2x)), n_non2x_libraries = as.integer(n_non2x),
    mantel_r_gower_dist = if (is.finite(mant_res$r)) round(as.numeric(mant_res$r), 6) else NA_real_,
    mantel_p_gower_dist = if (is.finite(mant_res$p)) round(as.numeric(mant_res$p), 4) else NA_real_,
    procrustes_r_pcoa12 = if (is.finite(proc_res$r)) round(as.numeric(proc_res$r), 6) else NA_real_,
    procrustes_p_pcoa12 = if (is.finite(proc_res$p)) round(as.numeric(proc_res$p), 4) else NA_real_,
    snmf_k_mixed = if (length(best_k_mixed) > 0L) as.integer(best_k_mixed[1L]) else NA_integer_, snmf_ce_mixed = ce_mix_v,
    snmf_k_uniform_2x = as.integer(ce_2x$best_k), snmf_ce_uniform_2x = ce_2x_v,
    loro_acc_mixed = la_mix_v, loro_acc_uniform_2x = la_2x_v,
    max_abs_dosage_shift = round(as.numeric(proj_2x$max_shift), 6), stringsAsFactors = FALSE
  )

  write_audit_csv <- function(df, p) {
    dir.create(dirname(p), recursive = TRUE, showWarnings = FALSE)
    if (requireNamespace("readr", quietly = TRUE)) readr::write_csv(df, p, na = "") else utils::write.csv(df, p, row.names = FALSE, na = "")
  }
  has_out <- !is.null(out_dir) && nzchar(trimws(as.character(out_dir)))
  has_tbl <- !is.null(tables_dir) && nzchar(trimws(as.character(tables_dir)))
  if (has_out) write_audit_csv(sens_df, file.path(out_dir, "ploidy_prior_sensitivity_audit.csv"))
  if (has_tbl && (!has_out || normalizePath(tables_dir, mustWork = FALSE) != normalizePath(out_dir, mustWork = FALSE))) {
    write_audit_csv(sens_df, file.path(tables_dir, "ploidy_prior_sensitivity_audit.csv"))
  }
  sens_df
}
