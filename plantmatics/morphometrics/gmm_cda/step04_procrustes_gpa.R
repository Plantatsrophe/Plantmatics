# ==============================================================================
# Module: plantmatics/morphometrics/gmm_cda/step04_procrustes_gpa.R
# Exact 2D/3D Generalized Procrustes Analysis (GPA) via Kabsch SVD alignment,
# Centroid Size extraction, Procrustes tangent coordinates, and shape PCA.
# Pure POSIX ERE compliant; zero external geomorph dependency required.
# ==============================================================================

.kabsch_align_to_ref <- function(X, M) {
  # Align centered unit-centroid-size matrix X (p x k) onto reference M (p x k)
  sv <- svd(t(M) %*% X)
  R <- sv$v %*% t(sv$u)
  if (det(R) < 0.0) {
    v_fix <- sv$v
    v_fix[, ncol(v_fix)] <- -v_fix[, ncol(v_fix)]
    R <- v_fix %*% t(sv$u)
  }
  X %*% R
}

compute_procrustes_gpa_r <- function(landmarks_list, max_iter = 25L, tol = 1e-6) {
  if (!is.list(landmarks_list) || length(landmarks_list) < 3L) {
    return(list(scores_df = data.frame(), consensus_df = data.frame(), aligned_df = data.frame(), tangent_mat = matrix(numeric(0), 0, 0)))
  }

  # Extract valid landmark arrays of matching (p_landmarks x dim)
  mats <- list()
  meta <- list()
  ref_p <- NA_integer_
  ref_k <- NA_integer_

  for (item in landmarks_list) {
    raw_c <- item$coords
    if (is.null(raw_c)) next
    m <- if (is.matrix(raw_c)) raw_c else do.call(rbind, lapply(raw_c, as.numeric))
    if (!is.matrix(m) || nrow(m) < 3L || ncol(m) < 2L || any(!is.finite(m))) next
    storage.mode(m) <- "double"
    if (is.na(ref_p)) {
      ref_p <- nrow(m)
      ref_k <- ncol(m)
    }
    if (nrow(m) != ref_p || ncol(m) != ref_k) next
    mats[[length(mats) + 1L]] <- m
    meta[[length(meta) + 1L]] <- list(
      catalogNumber = as.character(item$catalogNumber %||% item$specimen_id %||% sprintf("LM_%03d", length(mats))),
      species_standardized = as.character(item$species_standardized %||% "Unknown"),
      is_calibrated_mm = isTRUE(item$is_calibrated_mm)
    )
  }
  n <- length(mats)
  if (n < 3L) {
    return(list(scores_df = data.frame(), consensus_df = data.frame(), aligned_df = data.frame(), tangent_mat = matrix(numeric(0), 0, 0)))
  }

  # 1. Center and scale each configuration to unit centroid size
  cs_vec <- numeric(n)
  aligned <- vector("list", n)
  for (i in seq_len(n)) {
    xc <- scale(mats[[i]], center = TRUE, scale = FALSE)
    cs <- sqrt(sum(xc^2))
    cs_vec[i] <- cs
    aligned[[i]] <- if (is.finite(cs) && cs > 1e-9) xc / cs else xc
  }

  # 2. Iterative Procrustes superposition onto consensus shape M
  M <- aligned[[1L]]
  M <- M / max(1e-9, sqrt(sum(M^2)))
  for (iter in seq_len(as.integer(max_iter))) {
    for (i in seq_len(n)) {
      aligned[[i]] <- .kabsch_align_to_ref(aligned[[i]], M)
    }
    M_new <- Reduce(`+`, aligned) / n
    M_new <- scale(M_new, center = TRUE, scale = FALSE)
    M_new <- M_new / max(1e-9, sqrt(sum(M_new^2)))
    diff_m <- sqrt(sum((M_new - M)^2))
    M <- M_new
    if (is.finite(diff_m) && diff_m < tol) break
  }

  # 3. Build tangent-space coordinate matrix & Procrustes distances from consensus
  p_dim <- ref_p * ref_k
  tan_mat <- matrix(0.0, nrow = n, ncol = p_dim)
  proc_dist <- numeric(n)
  al_rows <- list()
  for (i in seq_len(n)) {
    delta <- aligned[[i]] - M
    tan_mat[i, ] <- as.vector(delta)
    proc_dist[i] <- sqrt(sum(delta^2))
    al_rows[[i]] <- data.frame(
      catalogNumber = meta[[i]]$catalogNumber,
      species_standardized = meta[[i]]$species_standardized,
      landmark_idx = seq_len(ref_p),
      x = aligned[[i]][, 1L],
      y = aligned[[i]][, 2L],
      stringsAsFactors = FALSE
    )
  }
  rownames(tan_mat) <- vapply(meta, `[[`, character(1), "catalogNumber")
  colnames(tan_mat) <- paste0("GPA_T", seq_len(p_dim))

  # 4. Procrustes PCA (rank-safe SVD)
  sv <- svd(scale(tan_mat, center = TRUE, scale = FALSE))
  k_keep <- min(4L, ncol(sv$u), sum(sv$d > 1e-8))
  k_keep <- max(1L, k_keep)
  pc_sc <- sv$u[, seq_len(k_keep), drop = FALSE] %*% diag(sv$d[seq_len(k_keep)], nrow = k_keep, ncol = k_keep)

  scores_df <- data.frame(
    catalogNumber = vapply(meta, `[[`, character(1), "catalogNumber"),
    species_standardized = vapply(meta, `[[`, character(1), "species_standardized"),
    is_calibrated_mm = vapply(meta, `[[`, logical(1), "is_calibrated_mm"),
    centroid_size = round(cs_vec, 5),
    log_centroid_size = round(log(pmax(1e-9, cs_vec)), 5),
    procrustes_dist_consensus = round(proc_dist, 5),
    GPA_PC1 = round(pc_sc[, 1L], 5),
    GPA_PC2 = if (k_keep >= 2L) round(pc_sc[, 2L], 5) else 0.0,
    GPA_PC3 = if (k_keep >= 3L) round(pc_sc[, 3L], 5) else 0.0,
    GPA_PC4 = if (k_keep >= 4L) round(pc_sc[, 4L], 5) else 0.0,
    stringsAsFactors = FALSE
  )
  consensus_df <- data.frame(
    landmark_idx = seq_len(ref_p),
    x = round(M[, 1L], 5),
    y = round(M[, 2L], 5),
    stringsAsFactors = FALSE
  )
  aligned_df <- do.call(rbind, al_rows)
  list(scores_df = scores_df, consensus_df = consensus_df, aligned_df = aligned_df, tangent_mat = tan_mat)
}
