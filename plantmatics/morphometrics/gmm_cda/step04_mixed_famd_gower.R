# ==============================================================================
# Module: plantmatics/morphometrics/gmm_cda/step04_mixed_famd_gower.R
# Universal mixed-type vascular-plant morphometrics engines:
#   1. Mixed Continuous + Discrete/Meristic Gower Dissimilarity & PCoA/FAMD
#   2. Per-Character Diagnostic Power Ranking (Kruskal-Wallis eps^2 & Cramer's V)
#      exporting key-ready trait rankings for Publication Studio dichotomous keys
#   3. Taxon Morphospace Disparity & Multi-Block Escoufier RV Modularity Tests
# Pure POSIX ERE compliant.
# ==============================================================================

compute_mixed_gower_famd_r <- function(spec_ids, taxa, cont_df = NULL, disc_df = NULL, num_axes = 4L) {
  n <- length(spec_ids)
  if (n < 4L) return(list(scores_df = data.frame(), dist_mat = matrix(0, 0, 0)))

  c_mat <- NULL
  if (is.data.frame(cont_df) && nrow(cont_df) > 0L && "catalogNumber" %in% names(cont_df)) {
    c_cols <- setdiff(names(cont_df), c("catalogNumber", "species_standardized", "organ_zone"))
    if (length(c_cols) > 0L) {
      mi <- match(spec_ids, as.character(cont_df$catalogNumber))
      cm <- as.matrix(cont_df[mi, c_cols, drop = FALSE])
      storage.mode(cm) <- "double"
      ok_c <- apply(cm, 2L, function(v) sum(is.finite(v)) >= 3L && diff(range(v, na.rm = TRUE)) > 1e-9)
      if (any(ok_c)) c_mat <- cm[, ok_c, drop = FALSE]
    }
  }

  d_mat_chr <- NULL
  if (is.data.frame(disc_df) && nrow(disc_df) > 0L && "catalogNumber" %in% names(disc_df)) {
    d_cols <- setdiff(names(disc_df), c("catalogNumber", "species_standardized", "organ_zone"))
    if (length(d_cols) > 0L) {
      mi <- match(spec_ids, as.character(disc_df$catalogNumber))
      dm <- as.data.frame(lapply(disc_df[mi, d_cols, drop = FALSE], function(v) {
        s <- trimws(as.character(v))
        s[is.na(s) | !nzchar(s) | s %in% c("NA", "NaN", "?")] <- NA_character_
        s
      }), stringsAsFactors = FALSE)
      ok_d <- vapply(dm, function(v) length(unique(stats::na.omit(v))) >= 2L, logical(1))
      if (any(ok_d)) d_mat_chr <- dm[, ok_d, drop = FALSE]
    }
  }
  if (is.null(c_mat) && is.null(d_mat_chr)) return(list(scores_df = data.frame(), dist_mat = matrix(0, 0, 0)))

  # Compute exact Gower dissimilarity matrix
  g_dist <- matrix(0.0, nrow = n, ncol = n)
  c_rng <- if (!is.null(c_mat)) apply(c_mat, 2L, function(v) max(1e-9, diff(range(v, na.rm = TRUE)))) else numeric(0)
  for (i in seq_len(n - 1L)) {
    for (j in (i + 1L):n) {
      num <- 0.0; den <- 0.0
      if (!is.null(c_mat)) {
        ok_ij <- is.finite(c_mat[i, ]) & is.finite(c_mat[j, ])
        if (any(ok_ij)) {
          num <- num + sum(abs(c_mat[i, ok_ij] - c_mat[j, ok_ij]) / c_rng[ok_ij])
          den <- den + sum(ok_ij)
        }
      }
      if (!is.null(d_mat_chr)) {
        for (k in seq_len(ncol(d_mat_chr))) {
          v1 <- d_mat_chr[i, k]; v2 <- d_mat_chr[j, k]
          if (!is.na(v1) && !is.na(v2)) {
            num <- num + if (identical(v1, v2)) 0.0 else 1.0
            den <- den + 1.0
          }
        }
      }
      val <- if (den > 0.0) num / den else 0.0
      g_dist[i, j] <- val; g_dist[j, i] <- val
    }
  }
  rownames(g_dist) <- spec_ids; colnames(g_dist) <- spec_ids

  k_out <- max(2L, min(as.integer(num_axes), n - 1L))
  fit <- stats::cmdscale(stats::as.dist(g_dist), k = k_out, eig = TRUE)
  pts <- if (is.matrix(fit$points)) fit$points else matrix(0.0, nrow = n, ncol = 2L)
  out_df <- data.frame(catalogNumber = spec_ids, species_standardized = taxa, stringsAsFactors = FALSE)
  for (j in seq_len(ncol(pts))) out_df[[paste0("Gower_Dim", j)]] <- round(pts[, j], 5)
  list(scores_df = out_df, dist_mat = g_dist)
}

compute_diagnostic_character_ranking_r <- function(spec_ids, taxa, cont_df = NULL, disc_df = NULL, top_n = 15L) {
  valid_tx <- !is.na(taxa) & nzchar(taxa) & taxa != "Unknown"
  if (length(unique(taxa[valid_tx])) < 2L) return(data.frame())
  rows <- list()

  # Continuous traits: Kruskal-Wallis epsilon-squared + per-taxon median/IQR key summary
  if (is.data.frame(cont_df) && nrow(cont_df) > 0L && "catalogNumber" %in% names(cont_df)) {
    mi <- match(spec_ids, as.character(cont_df$catalogNumber))
    c_cols <- setdiff(names(cont_df), c("catalogNumber", "species_standardized", "organ_zone"))
    for (cc in c_cols) {
      v <- suppressWarnings(as.numeric(cont_df[[cc]][mi]))
      ok <- valid_tx & is.finite(v)
      g <- taxa[ok]; x <- v[ok]
      u_g <- sort(unique(g))
      if (length(x) < 6L || length(u_g) < 2L || stats::sd(x) <= 1e-9) next
      kw <- tryCatch(stats::kruskal.test(x ~ factor(g)), error = function(e) NULL)
      if (is.null(kw)) next
      h_stat <- as.numeric(kw$statistic)
      k_g <- length(u_g); n_g <- length(x)
      eps2 <- max(0.0, min(1.0, (h_stat - k_g + 1.0) / max(1.0, n_g - k_g)))
      key_str <- paste(vapply(u_g, function(tx) {
        xv <- x[g == tx]
        sprintf("%s: %.2f (%.2f-%.2f)", tx, stats::median(xv), stats::quantile(xv, 0.25), stats::quantile(xv, 0.75))
      }, character(1)), collapse = " vs ")
      rows[[length(rows) + 1L]] <- data.frame(
        character_name = cc, character_type = "continuous",
        n_scored = n_g, n_taxa = k_g,
        statistic = round(h_stat, 4), effect_metric = "kruskal_eps2",
        diagnostic_score = round(eps2, 4), p_value = round(as.numeric(kw$p.value), 5),
        taxon_state_summary = key_str, stringsAsFactors = FALSE
      )
    }
  }

  # Discrete / meristic / categorical traits: Cramer's V + modal states for dichotomous keys
  if (is.data.frame(disc_df) && nrow(disc_df) > 0L && "catalogNumber" %in% names(disc_df)) {
    mi <- match(spec_ids, as.character(disc_df$catalogNumber))
    d_cols <- setdiff(names(disc_df), c("catalogNumber", "species_standardized", "organ_zone"))
    for (dc in d_cols) {
      v <- trimws(as.character(disc_df[[dc]][mi]))
      ok <- valid_tx & !is.na(v) & nzchar(v) & !(v %in% c("NA", "NaN", "?"))
      g <- taxa[ok]; x <- v[ok]
      u_g <- sort(unique(g))
      if (length(x) < 6L || length(u_g) < 2L || length(unique(x)) < 2L) next
      tbl <- table(g, x)
      chi <- suppressWarnings(tryCatch(stats::chisq.test(tbl, correct = FALSE), error = function(e) NULL))
      if (is.null(chi)) next
      c2 <- as.numeric(chi$statistic)
      k_min <- max(1L, min(nrow(tbl) - 1L, ncol(tbl) - 1L))
      cram_v <- min(1.0, sqrt(max(0.0, c2) / (sum(tbl) * k_min)))
      key_str <- paste(vapply(u_g, function(tx) {
        tb <- sort(table(x[g == tx]), decreasing = TRUE)
        sprintf("%s: %s (%.0f%%)", tx, names(tb)[1L], 100.0 * as.numeric(tb[1L]) / sum(tb))
      }, character(1)), collapse = " vs ")
      rows[[length(rows) + 1L]] <- data.frame(
        character_name = dc, character_type = "discrete",
        n_scored = sum(tbl), n_taxa = length(u_g),
        statistic = round(c2, 4), effect_metric = "cramers_v",
        diagnostic_score = round(cram_v, 4), p_value = round(as.numeric(chi$p.value), 5),
        taxon_state_summary = key_str, stringsAsFactors = FALSE
      )
    }
  }
  if (length(rows) == 0L) return(data.frame())
  out <- do.call(rbind, rows)
  out <- out[order(-out$diagnostic_score, out$p_value, out$character_name), , drop = FALSE]
  utils::head(out, as.integer(max(1L, top_n)))
}

.escoufier_rv_stat <- function(X1, X2) {
  A <- scale(X1, center = TRUE, scale = FALSE)
  B <- scale(X2, center = TRUE, scale = FALSE)
  S12 <- t(A) %*% B
  S11 <- t(A) %*% A
  S22 <- t(B) %*% B
  denom <- sqrt(sum(S11^2) * sum(S22^2))
  if (!is.finite(denom) || denom <= 1e-12) return(0.0)
  min(1.0, max(0.0, sum(S12^2) / denom))
}

compute_disparity_and_modularity_rv_r <- function(scores_mat, taxa, block_mats = list(), n_perms = 199L, seed = 202612L) {
  disp_rows <- list()
  if (is.matrix(scores_mat) && nrow(scores_mat) >= 4L && ncol(scores_mat) >= 1L) {
    u_tx <- sort(unique(taxa[!is.na(taxa) & nzchar(taxa) & taxa != "Unknown"]))
    for (tx in u_tx) {
      idx <- which(taxa == tx)
      if (length(idx) < 2L) next
      sub <- scores_mat[idx, , drop = FALSE]
      sum_var <- sum(apply(sub, 2L, stats::var, na.rm = TRUE), na.rm = TRUE)
      mean_pw <- mean(as.numeric(stats::dist(sub)), na.rm = TRUE)
      disp_rows[[length(disp_rows) + 1L]] <- data.frame(
        taxon = tx, n_specimens = length(idx),
        morphospace_disparity_var = round(sum_var, 5),
        mean_pairwise_dist = round(mean_pw, 5),
        stringsAsFactors = FALSE
      )
    }
  }
  disp_df <- if (length(disp_rows) > 0L) do.call(rbind, disp_rows) else data.frame()

  rv_rows <- list()
  bnms <- names(block_mats)
  if (length(bnms) >= 2L) {
    set.seed(as.integer(seed))
    np <- max(49L, as.integer(n_perms))
    for (i in seq_len(length(bnms) - 1L)) {
      for (j in (i + 1L):length(bnms)) {
        X1 <- block_mats[[bnms[i]]]; X2 <- block_mats[[bnms[j]]]
        if (!is.matrix(X1) || !is.matrix(X2) || nrow(X1) != nrow(X2) || nrow(X1) < 5L) next
        obs_rv <- .escoufier_rv_stat(X1, X2)
        ge <- 0L
        for (b in seq_len(np)) {
          if (.escoufier_rv_stat(X1, X2[sample.int(nrow(X2)), , drop = FALSE]) >= obs_rv - 1e-12) ge <- ge + 1L
        }
        rv_rows[[length(rv_rows) + 1L]] <- data.frame(
          block_a = bnms[i], block_b = bnms[j],
          n_specimens = nrow(X1), escoufier_rv = round(obs_rv, 4),
          p_value = round((ge + 1.0) / (np + 1.0), 4),
          integration_call = if (obs_rv >= 0.50 && ((ge + 1.0) / (np + 1.0)) < 0.05) "Integrated" else "Modular",
          stringsAsFactors = FALSE
        )
      }
    }
  }
  rv_df <- if (length(rv_rows) > 0L) do.call(rbind, rv_rows) else data.frame()
  list(disparity_df = disp_df, modularity_df = rv_df)
}
