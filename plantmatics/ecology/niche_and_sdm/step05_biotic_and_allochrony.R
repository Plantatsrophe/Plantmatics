# ==============================================================================
# Module: plantmatics/ecology/niche_and_sdm/step05_biotic_and_allochrony.R
# Modular Step 05 engines for:
#   1. All-biome circular flowering overlap (Ridout-Linkie Delta-4) & phase tests
#   2. In-situ lab soil chemistry PERMANOVA / Wilcoxon & Ca:Mg serpentine audit
#   3. Associate-species community NMDS / PERMANOVA & Dufrene-Legendre IndVal
# Pure POSIX ERE compliant.
# ==============================================================================

.circular_kde_grid <- function(theta_rad, grid_rad, kappa = 6.0) {
  if (length(theta_rad) == 0L) return(rep(0.0, length(grid_rad)))
  # Circular von Mises kernel density normalized so integral over [0, 2*pi] equals 1
  b0 <- besselI(kappa, 0)
  dens <- vapply(grid_rad, function(g) mean(exp(kappa * cos(g - theta_rad))) / (2.0 * pi * b0), numeric(1))
  step_rad <- (2.0 * pi) / length(grid_rad)
  tot <- sum(dens) * step_rad
  if (is.finite(tot) && tot > 0.0) dens / tot else dens
}

.circular_mean_doy <- function(doy_vec) {
  th <- 2.0 * pi * (doy_vec - 1.0) / 365.25
  s <- mean(sin(th)); c_v <- mean(cos(th))
  ang <- atan2(s, c_v)
  if (ang < 0.0) ang <- ang + 2.0 * pi
  r_bar <- sqrt(s * s + c_v * c_v)
  list(mean_doy = round(1.0 + ang * 365.25 / (2.0 * pi), 1), r_bar = round(r_bar, 4), mean_rad = ang)
}

compute_allochronic_overlap_r <- function(doy_df, bootstrap_reps = 200L, seed = 202612L) {
  if (!is.data.frame(doy_df) || nrow(doy_df) == 0L) {
    return(list(taxon_df = data.frame(), pairwise_df = data.frame(), curve_df = data.frame()))
  }
  d_col <- intersect(c("doy", "collection_doy", "flowering_doy"), names(doy_df))[1L]
  sp_col <- intersect(c("species_standardized", "taxon", "scientificName"), names(doy_df))[1L]
  if (is.na(d_col) || is.na(sp_col)) return(list(taxon_df = data.frame(), pairwise_df = data.frame(), curve_df = data.frame()))

  doy <- suppressWarnings(as.numeric(doy_df[[d_col]]))
  sp <- trimws(as.character(doy_df[[sp_col]]))
  ok <- is.finite(doy) & doy >= 1 & doy <= 366 & nzchar(sp) & sp != "Unknown"
  if (sum(ok) < 4L) return(list(taxon_df = data.frame(), pairwise_df = data.frame(), curve_df = data.frame()))

  sub <- data.frame(taxon = sp[ok], doy = doy[ok], stringsAsFactors = FALSE)
  taxa <- sort(unique(sub$taxon))
  grid_doy <- seq(1, 365, length.out = 180L)
  grid_rad <- 2.0 * pi * (grid_doy - 1.0) / 365.25
  step_rad <- (2.0 * pi) / length(grid_rad)

  tx_rows <- list()
  curve_rows <- list()
  dens_by_tx <- list()
  for (tx in taxa) {
    dv <- sub$doy[sub$taxon == tx]
    if (length(dv) < 2L) next
    cm <- .circular_mean_doy(dv)
    kap <- max(2.0, min(14.0, 2.0 + 10.0 * cm$r_bar))
    kd <- .circular_kde_grid(2.0 * pi * (dv - 1.0) / 365.25, grid_rad, kappa = kap)
    dens_by_tx[[tx]] <- kd
    tx_rows[[length(tx_rows) + 1L]] <- data.frame(
      taxon = tx, n_dated = length(dv), circular_mean_doy = cm$mean_doy,
      circular_concentration_r = cm$r_bar, stringsAsFactors = FALSE
    )
    curve_rows[[length(curve_rows) + 1L]] <- data.frame(
      taxon = tx, doy = grid_doy, density = kd, stringsAsFactors = FALSE
    )
  }

  pw_rows <- list()
  valid_tx <- names(dens_by_tx)
  if (length(valid_tx) >= 2L) {
    set.seed(as.integer(seed))
    n_rep <- max(50L, as.integer(bootstrap_reps))
    for (i in seq_len(length(valid_tx) - 1L)) {
      for (j in (i + 1L):length(valid_tx)) {
        t1 <- valid_tx[i]; t2 <- valid_tx[j]
        d1 <- sub$doy[sub$taxon == t1]; d2 <- sub$doy[sub$taxon == t2]
        delta4 <- min(1.0, max(0.0, sum(pmin(dens_by_tx[[t1]], dens_by_tx[[t2]])) * step_rad))
        cm1 <- .circular_mean_doy(d1); cm2 <- .circular_mean_doy(d2)
        ang_diff <- abs(atan2(sin(cm1$mean_rad - cm2$mean_rad), cos(cm1$mean_rad - cm2$mean_rad)))
        days_sep <- round(ang_diff * 365.25 / (2.0 * pi), 1)
        # Permutation phase test (deterministic)
        pooled <- c(d1, d2)
        n1 <- length(d1)
        obs_stat <- 1.0 - cos(cm1$mean_rad - cm2$mean_rad)
        ge <- 0L
        for (b in seq_len(n_rep)) {
          idx <- sample.int(length(pooled), n1, replace = FALSE)
          m1 <- .circular_mean_doy(pooled[idx])$mean_rad
          m2 <- .circular_mean_doy(pooled[-idx])$mean_rad
          if ((1.0 - cos(m1 - m2)) >= obs_stat - 1e-12) ge <- ge + 1L
        }
        pval <- (ge + 1.0) / (n_rep + 1.0)
        pw_rows[[length(pw_rows) + 1L]] <- data.frame(
          taxon_a = t1, taxon_b = t2, n_a = length(d1), n_b = length(d2),
          delta4_overlap = round(delta4, 4), phase_shift_days = days_sep,
          phase_test_p = round(pval, 4),
          allochronic_isolation_flag = (delta4 < 0.50 && pval < 0.05),
          stringsAsFactors = FALSE
        )
      }
    }
  }
  list(
    taxon_df = if (length(tx_rows) > 0L) do.call(rbind, tx_rows) else data.frame(),
    pairwise_df = if (length(pw_rows) > 0L) do.call(rbind, pw_rows) else data.frame(),
    curve_df = if (length(curve_rows) > 0L) do.call(rbind, curve_rows) else data.frame()
  )
}

.perm_permanova_r <- function(dist_mat, groups, n_perms = 199L, seed = 202612L) {
  n <- length(groups)
  u_g <- unique(groups)
  if (n < 4L || length(u_g) < 2L) return(list(pseudo_f = NA_real_, r2 = NA_real_, p_value = NA_real_))
  d2 <- as.matrix(dist_mat)^2
  ss_tot <- sum(d2) / (2.0 * n)
  if (!is.finite(ss_tot) || ss_tot <= 0.0) return(list(pseudo_f = 0.0, r2 = 0.0, p_value = 1.0))

  calc_f <- function(g) {
    ss_w <- 0.0
    for (lvl in u_g) {
      idx <- which(g == lvl)
      if (length(idx) >= 2L) ss_w <- ss_w + sum(d2[idx, idx]) / (2.0 * length(idx))
    }
    ss_b <- max(0.0, ss_tot - ss_w)
    r2 <- ss_b / ss_tot
    df1 <- length(u_g) - 1L
    df2 <- n - length(u_g)
    pf <- if (ss_w > 0.0 && df2 > 0L) (ss_b / df1) / (ss_w / df2) else 0.0
    c(pf = pf, r2 = r2)
  }
  obs <- calc_f(groups)
  set.seed(as.integer(seed))
  ge <- 0L
  for (b in seq_len(max(49L, as.integer(n_perms)))) {
    if (calc_f(sample(groups))[["pf"]] >= obs[["pf"]] - 1e-12) ge <- ge + 1L
  }
  list(pseudo_f = round(obs[["pf"]], 4), r2 = round(obs[["r2"]], 4), p_value = round((ge + 1.0) / (max(49L, as.integer(n_perms)) + 1.0), 4))
}

compute_lab_soil_chemistry_r <- function(soil_df, n_perms = 199L, seed = 202612L) {
  if (!is.data.frame(soil_df) || nrow(soil_df) < 3L) {
    return(list(summary_df = data.frame(), permanova_df = data.frame(), raw_df = data.frame()))
  }
  sp_col <- intersect(c("species_standardized", "taxon"), names(soil_df))[1L]
  if (is.na(sp_col)) soil_df$species_standardized <- "Target Taxon" else soil_df$species_standardized <- trimws(as.character(soil_df[[sp_col]]))
  soil_df <- soil_df[nzchar(soil_df$species_standardized) & !is.na(soil_df$species_standardized), , drop = FALSE]

  chem_cols <- intersect(c("lab_ph", "lab_ca_ppm", "lab_mg_ppm", "lab_ca_mg_ratio", "lab_om_pct", "lab_ec_ds_m", "lab_ni_ppm", "lab_cr_ppm", "lab_n_pct", "lab_p_ppm", "lab_k_ppm"), names(soil_df))
  if (length(chem_cols) == 0L) return(list(summary_df = data.frame(), permanova_df = data.frame(), raw_df = soil_df))

  for (cc in chem_cols) soil_df[[cc]] <- suppressWarnings(as.numeric(soil_df[[cc]]))
  taxa <- sort(unique(soil_df$species_standardized))
  rows <- list()
  for (tx in taxa) {
    sub <- soil_df[soil_df$species_standardized == tx, , drop = FALSE]
    n_serp <- if ("lab_ca_mg_ratio" %in% names(sub)) sum(is.finite(sub$lab_ca_mg_ratio) & sub$lab_ca_mg_ratio < 1.0) else 0L
    for (cc in chem_cols) {
      vals <- sub[[cc]][is.finite(sub[[cc]])]
      if (length(vals) == 0L) next
      rows[[length(rows) + 1L]] <- data.frame(
        taxon = tx, variable = cc, n = length(vals),
        median = round(stats::median(vals), 4), iqr = round(stats::IQR(vals), 4),
        n_serpentine_ca_mg_lt1 = as.integer(n_serp),
        stringsAsFactors = FALSE
      )
    }
  }
  summary_df <- if (length(rows) > 0L) do.call(rbind, rows) else data.frame()

  # Multivariate PERMANOVA across scaled soil chemistry matrix
  mat <- as.matrix(soil_df[, chem_cols, drop = FALSE])
  keep_c <- apply(mat, 2L, function(v) sum(is.finite(v)) >= 3L && stats::sd(v, na.rm = TRUE) > 0.0)
  perm_df <- data.frame()
  if (sum(keep_c) >= 1L && length(taxa) >= 2L) {
    mat_k <- mat[, keep_c, drop = FALSE]
    for (j in seq_len(ncol(mat_k))) {
      v <- mat_k[, j]; m_v <- stats::median(v, na.rm = TRUE); s_v <- stats::sd(v, na.rm = TRUE)
      v[!is.finite(v)] <- m_v
      mat_k[, j] <- (v - mean(v)) / max(1e-9, s_v)
    }
    res_p <- .perm_permanova_r(stats::dist(mat_k, method = "euclidean"), soil_df$species_standardized, n_perms = n_perms, seed = seed)
    perm_df <- data.frame(
      test = "Lab_Soil_Chemistry_PERMANOVA", n_samples = nrow(mat_k), n_taxa = length(taxa),
      n_variables = ncol(mat_k), pseudo_F = res_p$pseudo_f, R2 = res_p$r2, p_value = res_p$p_value,
      stringsAsFactors = FALSE
    )
  }
  list(summary_df = summary_df, permanova_df = perm_df, raw_df = soil_df)
}

compute_community_biotic_indval_r <- function(comm_df, dissimilarity = "bray", n_perms = 199L, seed = 202612L) {
  if (!is.data.frame(comm_df) || nrow(comm_df) < 4L || ncol(comm_df) < 3L) {
    return(list(indval_df = data.frame(), ordination_df = data.frame(), permanova_df = data.frame()))
  }
  meta_cols <- intersect(c("plot_id", "catalogNumber", "species_standardized", "decimalLatitude", "decimalLongitude"), names(comm_df))
  assoc_cols <- setdiff(names(comm_df), meta_cols)
  if (length(assoc_cols) < 2L) return(list(indval_df = data.frame(), ordination_df = data.frame(), permanova_df = data.frame()))

  mat <- as.matrix(comm_df[, assoc_cols, drop = FALSE])
  storage.mode(mat) <- "numeric"
  mat[!is.finite(mat) | mat < 0.0] <- 0.0
  row_ok <- rowSums(mat) > 0.0
  if (sum(row_ok) < 4L) return(list(indval_df = data.frame(), ordination_df = data.frame(), permanova_df = data.frame()))

  mat <- mat[row_ok, , drop = FALSE]
  grp <- if ("species_standardized" %in% names(comm_df)) trimws(as.character(comm_df$species_standardized[row_ok])) else rep("Plot", nrow(mat))
  grp[!nzchar(grp) | is.na(grp)] <- "Unknown"
  pids <- if ("plot_id" %in% names(comm_df)) as.character(comm_df$plot_id[row_ok]) else sprintf("PLOT_%03d", seq_len(nrow(mat)))

  # Compute exact Bray-Curtis or Jaccard dissimilarity
  n <- nrow(mat)
  d_mat <- matrix(0.0, nrow = n, ncol = n)
  for (i in seq_len(n - 1L)) {
    for (j in (i + 1L):n) {
      if (identical(dissimilarity, "jaccard")) {
        a <- sum(mat[i, ] > 0 & mat[j, ] > 0); u <- sum(mat[i, ] > 0 | mat[j, ] > 0)
        d <- if (u > 0L) 1.0 - (a / u) else 0.0
      } else {
        s <- sum(mat[i, ] + mat[j, ])
        d <- if (s > 0.0) sum(abs(mat[i, ] - mat[j, ])) / s else 0.0
      }
      d_mat[i, j] <- d; d_mat[j, i] <- d
    }
  }
  fit <- stats::cmdscale(stats::as.dist(d_mat), k = 2L, eig = TRUE)
  pts <- if (is.matrix(fit$points)) fit$points else matrix(0.0, nrow = n, ncol = 2L)
  ord_df <- data.frame(
    plot_id = pids, species_standardized = grp,
    Axis1 = pts[, 1L], Axis2 = if (ncol(pts) >= 2L) pts[, 2L] else 0.0,
    stringsAsFactors = FALSE
  )

  # Dufrene-Legendre IndVal per associate taxon across focal taxa
  taxa <- sort(unique(grp))
  iv_rows <- list()
  for (ac in assoc_cols) {
    v <- mat[, ac]
    mean_by_g <- vapply(taxa, function(g) mean(v[grp == g]), numeric(1))
    tot_m <- sum(mean_by_g)
    if (tot_m <= 0.0) next
    for (k in seq_along(taxa)) {
      g <- taxa[k]
      spec <- mean_by_g[k] / tot_m
      fid <- mean(v[grp == g] > 0.0)
      iv_rows[[length(iv_rows) + 1L]] <- data.frame(
        focal_taxon = g, associate_species = ac,
        specificity = round(spec, 4), fidelity = round(fid, 4),
        indval_pct = round(100.0 * spec * fid, 2),
        stringsAsFactors = FALSE
      )
    }
  }
  indval_df <- if (length(iv_rows) > 0L) {
    df_i <- do.call(rbind, iv_rows)
    df_i[order(-df_i$indval_pct, df_i$focal_taxon), , drop = FALSE]
  } else data.frame()

  perm_df <- data.frame()
  if (length(taxa) >= 2L) {
    res_p <- .perm_permanova_r(d_mat, grp, n_perms = n_perms, seed = seed)
    perm_df <- data.frame(
      test = "Community_Biotic_PERMANOVA", dissimilarity = dissimilarity,
      n_plots = n, n_associates = ncol(mat), n_taxa = length(taxa),
      pseudo_F = res_p$pseudo_f, R2 = res_p$r2, p_value = res_p$p_value,
      stringsAsFactors = FALSE
    )
  }
  list(indval_df = indval_df, ordination_df = ord_df, permanova_df = perm_df)
}
