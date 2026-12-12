# ==============================================================================
# Module: plantmatics/genomics/phylo/step06_single_locus_delimitation.R
# Single- and few-locus DNA barcoding / Sanger delimitation: K80/TN93/raw
# pairwise distances, per-taxon Barcode Gap Ratio, NJ reciprocal monophyly,
# and ASAP-style distance-threshold species partitioning.
# Pure POSIX ERE compliant.
# ==============================================================================
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
if (!exists("%||%", mode = "function")) `%||%` <- function(a, b) if (!is.null(a) && length(a) > 0L && !is.na(a[1L]) && nzchar(trimws(as.character(a[1L])))) a else b

.s06_barcode_asap_partition <- function(d_mat) {
  n <- nrow(d_mat)
  if (n < 4L) return(list(best_threshold = NA_real_, best_k = 1L, clusters = rep(1L, n), asap_score = NA_real_))
  hc <- stats::hclust(stats::as.dist(d_mat), method = "average")
  hs <- sort(unique(hc$height[is.finite(hc$height) & hc$height > 1e-6]))
  if (length(hs) == 0L) return(list(best_threshold = 0.0, best_k = 1L, clusters = rep(1L, n), asap_score = 0.0))

  cands <- unique(c(hs * 0.999, stats::quantile(hs, probs = seq(0.15, 0.85, by = 0.1), na.rm = TRUE)))
  best_score <- -Inf
  best_t <- cands[1L]
  best_cl <- rep(1L, n)
  for (th in cands) {
    cl <- stats::cutree(hc, h = th)
    k <- length(unique(cl))
    if (k < 2L || k >= n) next
    # Barcode-gap silhouette proxy: mean(min_between - max_within)
    gaps <- vapply(unique(cl), function(cid) {
      in_i <- which(cl == cid)
      out_i <- which(cl != cid)
      intra <- if (length(in_i) >= 2L) max(d_mat[in_i, in_i, drop = FALSE], na.rm = TRUE) else 0.0
      inter <- min(d_mat[in_i, out_i, drop = FALSE], na.rm = TRUE)
      (inter - intra) / max(1e-6, max(inter, intra))
    }, numeric(1L))
    sc <- mean(gaps, na.rm = TRUE)
    if (is.finite(sc) && sc > best_score) {
      best_score <- sc; best_t <- th; best_cl <- cl
    }
  }
  list(
    best_threshold = round(as.numeric(best_t), 5),
    best_k = as.integer(length(unique(best_cl))),
    clusters = as.integer(best_cl),
    asap_score = if (is.finite(best_score)) round(best_score, 4) else NA_real_
  )
}

run_single_locus_barcode_delim_r <- function(
  aln_manifest_path,
  pass_df,
  model = "K80"
) {
  if (!nzchar(aln_manifest_path) || !file.exists(aln_manifest_path) ||
      !requireNamespace("ape", quietly = TRUE) || !requireNamespace("jsonlite", quietly = TRUE)) {
    return(list(locus_summary_df = data.frame(), taxon_gap_df = data.frame(), asap_clusters_df = data.frame()))
  }
  entries <- tryCatch(jsonlite::fromJSON(aln_manifest_path, simplifyDataFrame = FALSE), error = function(e) list())
  if (length(entries) == 0L) {
    return(list(locus_summary_df = data.frame(), taxon_gap_df = data.frame(), asap_clusters_df = data.frame()))
  }

  sid_to_tax <- stats::setNames(as.character(pass_df$species_standardized), as.character(pass_df$genetic_sample_id))
  loc_rows <- list()
  gap_rows <- list()
  asap_rows <- list()

  for (ent in entries) {
    fa_p <- as.character(ent$path %||% "")
    loc_id <- as.character(ent$locus_id %||% basename(fa_p))
    comp <- as.character(ent$compartment %||% "nuclear")
    if (!nzchar(fa_p) || !file.exists(fa_p)) next
    dna <- tryCatch(ape::read.dna(fa_p, format = "fasta", as.matrix = TRUE), error = function(e) NULL)
    if (is.null(dna) || !is.matrix(dna) || nrow(dna) < 4L) next

    d_mat <- tryCatch(as.matrix(ape::dist.dna(dna, model = model, pairwise.deletion = TRUE)), error = function(e) NULL)
    if (is.null(d_mat) || any(!is.finite(d_mat))) {
      d_mat <- tryCatch(as.matrix(ape::dist.dna(dna, model = "raw", pairwise.deletion = TRUE)), error = function(e) NULL)
    }
    if (is.null(d_mat)) next
    d_mat[!is.finite(d_mat)] <- stats::median(d_mat[is.finite(d_mat)], na.rm = TRUE)
    diag(d_mat) <- 0.0

    tips <- rownames(d_mat)
    taxa <- ifelse(tips %in% names(sid_to_tax) & nzchar(sid_to_tax[tips]), sid_to_tax[tips], tips)
    u_taxa <- sort(unique(taxa[!is.na(taxa) & nzchar(taxa)]))
    nj_tr <- tryCatch(ape::nj(stats::as.dist(d_mat)), error = function(e) NULL)
    asap <- .s06_barcode_asap_partition(d_mat)

    ratios <- numeric(0)
    for (tx in u_taxa) {
      in_i <- which(taxa == tx)
      out_i <- which(taxa != tx)
      if (length(out_i) == 0L) next
      max_intra <- if (length(in_i) >= 2L) max(d_mat[in_i, in_i, drop = FALSE], na.rm = TRUE) else 0.0
      min_inter <- min(d_mat[in_i, out_i, drop = FALSE], na.rm = TRUE)
      gap_ratio <- min_inter / max(1e-5, max_intra)
      is_mono <- if (!is.null(nj_tr) && length(in_i) >= 2L) {
        tryCatch(isTRUE(ape::is.monophyletic(nj_tr, tips[in_i])), error = function(e) NA)
      } else NA
      ratios <- c(ratios, gap_ratio)
      gap_rows[[length(gap_rows) + 1L]] <- data.frame(
        locus_id = loc_id, compartment = comp, taxon = tx, n_seqs = as.integer(length(in_i)),
        max_intraspecific_dist = round(max_intra, 5), min_interspecific_dist = round(min_inter, 5),
        barcode_gap_ratio = round(min(999.0, gap_ratio), 3),
        has_barcode_gap = as.integer(min_inter > max_intra),
        nj_monophyletic = if (is.na(is_mono)) NA_integer_ else as.integer(is_mono),
        stringsAsFactors = FALSE
      )
    }

    loc_rows[[length(loc_rows) + 1L]] <- data.frame(
      locus_id = loc_id, compartment = comp, n_sequences = as.integer(nrow(d_mat)),
      n_taxa = as.integer(length(u_taxa)), alignment_bp = as.integer(ncol(dna)),
      median_barcode_gap_ratio = if (length(ratios) > 0L) round(stats::median(ratios, na.rm = TRUE), 3) else NA_real_,
      asap_threshold = asap$best_threshold, asap_k = asap$best_k, asap_gap_score = asap$asap_score,
      stringsAsFactors = FALSE
    )

    asap_rows[[length(asap_rows) + 1L]] <- data.frame(
      locus_id = loc_id, genetic_sample_id = tips, species_standardized = taxa,
      asap_partition_cluster = sprintf("ASAP_C%d", asap$clusters), stringsAsFactors = FALSE
    )
  }

  list(
    locus_summary_df = if (length(loc_rows) > 0L) do.call(rbind, loc_rows) else data.frame(),
    taxon_gap_df = if (length(gap_rows) > 0L) do.call(rbind, gap_rows) else data.frame(),
    asap_clusters_df = if (length(asap_rows) > 0L) do.call(rbind, asap_rows) else data.frame()
  )
}
