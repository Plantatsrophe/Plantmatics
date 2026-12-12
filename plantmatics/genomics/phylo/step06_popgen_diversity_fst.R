# ==============================================================================
# Module: plantmatics/genomics/phylo/step06_popgen_diversity_fst.R
# Per-taxon genetic diversity (Ho, He, FIS, pi, Watterson theta, Tajima D),
# pairwise Hudson FST (parallel via plantmatics_par_lapply), and permutation AMOVA.
# Pure POSIX ERE compliant; deterministic across 1 vs N workers.
# ==============================================================================
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)

.s06_harmonic_a1 <- function(n_chrom) {
  if (n_chrom < 2L) return(1.0)
  sum(1.0 / seq_len(n_chrom - 1L))
}

.s06_taxon_diversity_one <- function(tx, idx, P_mat) {
  sub_p <- P_mat[idx, , drop = FALSE]
  n_ind <- nrow(sub_p)
  n_loci <- ncol(sub_p)
  if (n_ind < 1L || n_loci < 1L) {
    return(data.frame(
      taxon = tx, n_samples = as.integer(n_ind), n_polymorphic_loci = 0L,
      mean_ho = NA_real_, mean_he = NA_real_, mean_fis = NA_real_,
      pi_diversity = NA_real_, watterson_theta = NA_real_, tajima_d_approx = NA_real_,
      stringsAsFactors = FALSE
    ))
  }
  het_m <- is.finite(sub_p) & (sub_p > 0.15) & (sub_p < 0.85)
  ho_loci <- colMeans(het_m, na.rm = TRUE)
  p_bar <- colMeans(sub_p, na.rm = TRUE)
  n_eff <- colSums(is.finite(sub_p))
  valid_l <- which(n_eff >= 1L & is.finite(p_bar))
  if (length(valid_l) == 0L) {
    return(data.frame(
      taxon = tx, n_samples = as.integer(n_ind), n_polymorphic_loci = 0L,
      mean_ho = NA_real_, mean_he = NA_real_, mean_fis = NA_real_,
      pi_diversity = NA_real_, watterson_theta = NA_real_, tajima_d_approx = NA_real_,
      stringsAsFactors = FALSE
    ))
  }
  pb <- p_bar[valid_l]
  ne <- n_eff[valid_l]
  # Unbiased Nei expected heterozygosity / per-site nucleotide diversity pi
  he_l <- 2.0 * pb * (1.0 - pb) * ifelse(ne > 1L, (2.0 * ne) / (2.0 * ne - 1.0), 1.0)
  mean_ho <- mean(ho_loci[valid_l], na.rm = TRUE)
  mean_he <- mean(he_l, na.rm = TRUE)
  fis <- if (is.finite(mean_he) && mean_he > 1e-6) 1.0 - (mean_ho / mean_he) else 0.0

  seg_sites <- sum(pb > 1e-6 & pb < (1.0 - 1e-6), na.rm = TRUE)
  n_chr <- max(2L, as.integer(round(2.0 * stats::median(ne, na.rm = TRUE))))
  a1 <- .s06_harmonic_a1(n_chr)
  pi_val <- mean(he_l, na.rm = TRUE)
  theta_w <- (seg_sites / max(1.0, as.numeric(length(valid_l)))) / a1
  taj_d <- if (is.finite(theta_w) && theta_w > 1e-6 && n_chr >= 4L) {
    (pi_val - theta_w) / sqrt(max(1e-8, (pi_val + theta_w) * 0.5 / max(1.0, as.numeric(seg_sites))))
  } else NA_real_

  data.frame(
    taxon = tx,
    n_samples = as.integer(n_ind),
    n_polymorphic_loci = as.integer(seg_sites),
    mean_ho = round(mean_ho, 4),
    mean_he = round(mean_he, 4),
    mean_fis = round(fis, 4),
    pi_diversity = round(pi_val, 5),
    watterson_theta = round(theta_w, 5),
    tajima_d_approx = if (is.finite(taj_d)) round(max(-5.0, min(5.0, taj_d)), 4) else NA_real_,
    stringsAsFactors = FALSE
  )
}

.s06_hudson_fst_pair <- function(p1, n1, p2, n2) {
  ok <- is.finite(p1) & is.finite(p2) & (n1 >= 1.0) & (n2 >= 1.0)
  if (sum(ok) < 2L) return(list(fst = NA_real_, dxy = NA_real_, n_loci = 0L))
  a1 <- p1[ok]; a2 <- p2[ok]
  c1 <- pmax(2.0, 2.0 * n1[ok]); c2 <- pmax(2.0, 2.0 * n2[ok])
  num_vec <- (a1 - a2)^2 - (a1 * (1.0 - a1)) / (c1 - 1.0) - (a2 * (1.0 - a2)) / (c2 - 1.0)
  den_vec <- a1 * (1.0 - a2) + a2 * (1.0 - a1)
  den_sum <- sum(den_vec, na.rm = TRUE)
  fst <- if (is.finite(den_sum) && den_sum > 1e-9) max(0.0, min(1.0, sum(num_vec, na.rm = TRUE) / den_sum)) else 0.0
  dxy <- mean(den_vec, na.rm = TRUE)
  list(fst = round(fst, 4), dxy = round(dxy, 5), n_loci = as.integer(sum(ok)))
}

compute_popgen_diversity_and_fst_r <- function(
  pass_df,
  dos_mat,
  n_amova_perms = 199L,
  seed = 202612L
) {
  taxa <- as.character(pass_df$species_standardized)
  valid_rows <- which(!is.na(taxa) & nzchar(trimws(taxa)))
  if (length(valid_rows) < 2L || ncol(dos_mat) < 1L) {
    return(list(diversity_df = data.frame(), pairwise_fst_df = data.frame(), amova_df = data.frame()))
  }
  max_d <- suppressWarnings(max(as.numeric(dos_mat), na.rm = TRUE))
  scale_d <- if (is.finite(max_d) && max_d > 1.05) max_d else 1.0
  P_mat <- dos_mat[valid_rows, , drop = FALSE] / scale_d
  tx_vec <- trimws(taxa[valid_rows])
  u_taxa <- sort(unique(tx_vec))

  div_rows <- lapply(u_taxa, function(tx) .s06_taxon_diversity_one(tx, which(tx_vec == tx), P_mat))
  diversity_df <- do.call(rbind, div_rows)

  # Precompute per-taxon allele frequencies and sample counts
  p_list <- lapply(u_taxa, function(tx) colMeans(P_mat[tx_vec == tx, , drop = FALSE], na.rm = TRUE))
  n_list <- lapply(u_taxa, function(tx) colSums(is.finite(P_mat[tx_vec == tx, , drop = FALSE])))
  names(p_list) <- u_taxa; names(n_list) <- u_taxa

  pair_idx <- list()
  if (length(u_taxa) >= 2L) {
    for (a in seq_len(length(u_taxa) - 1L)) {
      for (b in (a + 1L):length(u_taxa)) pair_idx[[length(pair_idx) + 1L]] <- c(a, b)
    }
  }

  eval_pair <- function(ab) {
    t1 <- u_taxa[ab[1L]]; t2 <- u_taxa[ab[2L]]
    res <- .s06_hudson_fst_pair(p_list[[t1]], n_list[[t1]], p_list[[t2]], n_list[[t2]])
    data.frame(
      taxon_a = t1, taxon_b = t2, hudson_fst = res$fst,
      d_xy = res$dxy, n_shared_loci = res$n_loci, stringsAsFactors = FALSE
    )
  }

  if (length(pair_idx) >= 6L && exists("plantmatics_par_lapply", mode = "function") && exists("resolve_plantmatics_workers", mode = "function")) {
    nw <- resolve_plantmatics_workers(16L, length(pair_idx))
    fst_list <- if (nw > 1L) plantmatics_par_lapply(pair_idx, eval_pair, mc.cores = nw) else lapply(pair_idx, eval_pair)
  } else {
    fst_list <- lapply(pair_idx, eval_pair)
  }
  pairwise_fst_df <- if (length(fst_list) > 0L) do.call(rbind, fst_list) else data.frame()

  # Distance-based AMOVA (Excoffier et al. 1992 Phi_ST with deterministic permutation test)
  amova_df <- data.frame()
  if (length(u_taxa) >= 2L && nrow(P_mat) >= 4L) {
    n_s <- nrow(P_mat)
    # Vectorized Euclidean squared distance with column-mean imputation for missing genotypes
    P_imp <- P_mat
    c_means <- colMeans(P_imp, na.rm = TRUE)
    c_means[!is.finite(c_means)] <- 0.0
    na_idx <- which(!is.finite(P_imp), arr.ind = TRUE)
    if (nrow(na_idx) > 0L) P_imp[na_idx] <- c_means[na_idx[, 2L]]
    D2 <- as.matrix(stats::dist(P_imp, method = "euclidean"))^2
    ss_tot <- sum(D2) / (2.0 * n_s)

    calc_phi <- function(lbls) {
      ss_w <- 0.0
      for (g in unique(lbls)) {
        gi <- which(lbls == g)
        if (length(gi) >= 2L) ss_w <- ss_w + sum(D2[gi, gi, drop = FALSE]) / (2.0 * length(gi))
      }
      ss_b <- max(0.0, ss_tot - ss_w)
      k_g <- length(unique(lbls))
      n_sizes <- as.numeric(table(lbls))
      n0 <- (n_s - sum(n_sizes^2) / n_s) / max(1.0, as.numeric(k_g - 1L))
      ms_w <- ss_w / max(1.0, as.numeric(n_s - k_g))
      ms_b <- ss_b / max(1.0, as.numeric(k_g - 1L))
      var_b <- max(0.0, (ms_b - ms_w) / max(1e-6, n0))
      var_w <- max(1e-9, ms_w)
      var_b / (var_b + var_w)
    }

    phi_obs <- calc_phi(tx_vec)
    n_perm <- max(19L, as.integer(n_amova_perms))
    old_seed <- if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) get(".Random.seed", envir = .GlobalEnv) else NULL
    set.seed(as.integer(seed))
    perm_mat <- replicate(n_perm, sample(tx_vec, length(tx_vec), replace = FALSE))
    if (!is.null(old_seed)) assign(".Random.seed", old_seed, envir = .GlobalEnv)
    phi_null <- apply(perm_mat, 2L, calc_phi)
    p_val <- (1.0 + sum(phi_null >= phi_obs, na.rm = TRUE)) / (n_perm + 1.0)
    amova_df <- data.frame(
      n_samples = as.integer(n_s), n_taxa = as.integer(length(u_taxa)),
      amova_phi_st = round(phi_obs, 4), amova_p_value = round(p_val, 5),
      n_permutations = as.integer(n_perm), stringsAsFactors = FALSE
    )
  }

  list(diversity_df = diversity_df, pairwise_fst_df = pairwise_fst_df, amova_df = amova_df)
}
