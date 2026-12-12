# ==============================================================================
# Module: plantmatics/genomics/phylo/step06_ssr_aflp_distance_utils.R
# Marker-aware pairwise genetic distances: precomputed SSR Bruvo / user distances,
# Jaccard & Nei-Li dominant-marker (AFLP/ISSR) distances, and SNP allele-sharing.
# Pure POSIX ERE compliant.
# ==============================================================================
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)

compute_jaccard_aflp_distance_r <- function(bin_mat) {
  n <- nrow(bin_mat)
  ids <- rownames(bin_mat)
  d_mat <- matrix(0.0, nrow = n, ncol = n, dimnames = list(ids, ids))
  if (n < 2L) return(d_mat)
  for (i in seq_len(n - 1L)) {
    for (j in (i + 1L):n) {
      ok <- is.finite(bin_mat[i, ]) & is.finite(bin_mat[j, ])
      if (sum(ok) < 1L) {
        dij <- 0.5
      } else {
        a <- bin_mat[i, ok] > 0.5
        b <- bin_mat[j, ok] > 0.5
        un <- sum(a | b)
        dij <- if (un > 0L) 1.0 - (sum(a & b) / as.numeric(un)) else 0.0
      }
      d_mat[i, j] <- dij
      d_mat[j, i] <- dij
    }
  }
  d_mat
}

load_or_compute_marker_distance_r <- function(
  dos_mat,
  parsed_dir = "",
  marker_type = "snp",
  locus_weights = NULL
) {
  ids <- rownames(dos_mat)
  pre_p <- if (nzchar(parsed_dir)) file.path(parsed_dir, "precomputed_distance_matrix.tsv") else ""
  if (nzchar(pre_p) && file.exists(pre_p)) {
    ddf <- tryCatch(utils::read.delim(pre_p, check.names = FALSE, stringsAsFactors = FALSE), error = function(e) NULL)
    if (!is.null(ddf) && nrow(ddf) >= 2L && ncol(ddf) >= 3L) {
      d_ids <- as.character(ddf[[1L]])
      mat <- as.matrix(ddf[, -1L, drop = FALSE])
      storage.mode(mat) <- "numeric"
      rownames(mat) <- d_ids
      colnames(mat) <- as.character(names(ddf)[-1L])
      if (length(ids) > 0L && all(ids %in% rownames(mat)) && all(ids %in% colnames(mat))) {
        sub_m <- mat[ids, ids, drop = FALSE]
        sub_m[!is.finite(sub_m)] <- stats::median(sub_m[is.finite(sub_m)], na.rm = TRUE)
        diag(sub_m) <- 0.0
        return(list(dist = 0.5 * (sub_m + t(sub_m)), raw_dist = sub_m, metric = paste0("precomputed_", marker_type)))
      }
    }
  }

  m_low <- tolower(trimws(as.character(marker_type)[1L]))
  if (m_low %in% c("dominant_binary", "aflp", "issr")) {
    d_j <- compute_jaccard_aflp_distance_r(dos_mat)
    return(list(dist = d_j, raw_dist = d_j, metric = "jaccard_dominant_binary"))
  }

  if (exists(".compute_allele_sharing_distance", mode = "function")) {
    res <- .compute_allele_sharing_distance(dos_mat, locus_weights = locus_weights)
    res$metric <- "allele_sharing_dosage"
    return(res)
  }

  # Clean fallback allele-sharing distance
  n <- nrow(dos_mat)
  d_mat <- matrix(0.0, nrow = n, ncol = n, dimnames = list(ids, ids))
  if (n >= 2L) {
    for (i in seq_len(n - 1L)) {
      for (j in (i + 1L):n) {
        ok <- is.finite(dos_mat[i, ]) & is.finite(dos_mat[j, ])
        dij <- if (sum(ok) >= 1L) mean(abs(dos_mat[i, ok] - dos_mat[j, ok])) else 0.5
        d_mat[i, j] <- dij
        d_mat[j, i] <- dij
      }
    }
  }
  list(dist = d_mat, raw_dist = d_mat, metric = "allele_sharing_dosage")
}
