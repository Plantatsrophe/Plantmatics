# ==============================================================================
# Module: scripts/analysis/step06_ld_and_triangulaR_utils.R
# Project: Plantmatics | Affiliation: UNC-Chapel Hill Herbarium (NCU)
#
# Description:
#   Step 06 linkage-disequilibrium thinning (1 SNP per RAD contig), biological
#   replicate collapsing, LORO-CV class audit, triangulaR/Beta-Binomial hybrid
#   helpers, external Dsuite Dtrios+Fbranch runner, and vegan partial RDA+dbMEM.
# ==============================================================================

if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)

thin_dosage_one_snp_per_contig <- function(dos_mat, locus_weights = NULL, min_keep = 12L) {
  if (is.null(dos_mat) || !is.matrix(dos_mat) || ncol(dos_mat) == 0L) {
    return(list(dos_mat = dos_mat, locus_weights = locus_weights, keep_idx = integer(0), n_raw = 0L, n_thinned = 0L))
  }
  n_raw <- ncol(dos_mat); cn <- colnames(dos_mat)
  if (is.null(cn) || length(cn) != n_raw) {
    return(list(dos_mat = dos_mat, locus_weights = locus_weights, keep_idx = seq_len(n_raw), n_raw = n_raw, n_thinned = n_raw))
  }
  has_pos <- grepl("[:_][0-9]+$", cn)
  contigs <- ifelse(has_pos, sub("[:_][0-9]+$", "", cn), cn)
  u_ctgs <- unique(contigs)
  if (length(u_ctgs) >= n_raw || length(u_ctgs) < min(as.integer(min_keep), n_raw)) {
    return(list(dos_mat = dos_mat, locus_weights = locus_weights, keep_idx = seq_len(n_raw), n_raw = n_raw, n_thinned = n_raw))
  }
  w_vec <- rep(1.0, n_raw)
  if (!is.null(locus_weights)) {
    if (!is.null(names(locus_weights))) {
      mt <- match(cn, names(locus_weights)); ok_w <- !is.na(mt)
      w_vec[ok_w] <- suppressWarnings(as.numeric(locus_weights[mt[ok_w]]))
    } else if (length(locus_weights) == n_raw) {
      w_vec <- suppressWarnings(as.numeric(locus_weights))
    }
    w_vec[!is.finite(w_vec)] <- 1.0
  }
  n_called <- colSums(is.finite(dos_mat))
  var_v <- apply(dos_mat, 2L, function(x) { fx <- x[is.finite(x)]; if (length(fx) >= 2L) stats::var(fx) else 0.0 })
  var_v[!is.finite(var_v)] <- 0.0
  ord_all <- order(-n_called, -w_vec, -var_v, seq_len(n_raw))
  keep_idx <- sort(ord_all[!duplicated(contigs[ord_all])])
  lw_out <- if (is.null(locus_weights)) NULL else if (!is.null(names(locus_weights))) locus_weights[intersect(cn[keep_idx], names(locus_weights))] else if (length(locus_weights) == n_raw) locus_weights[keep_idx] else locus_weights
  list(dos_mat = dos_mat[, keep_idx, drop = FALSE], locus_weights = lw_out, keep_idx = keep_idx, n_raw = n_raw, n_thinned = length(keep_idx))
}

collapse_bio_replicates_step06 <- function(pass_df, dos_mat = NULL, d_mat = NULL) {
  n <- if (is.data.frame(pass_df)) nrow(pass_df) else 0L
  if (n <= 1L || !("replicate_pair_id" %in% names(pass_df))) {
    return(list(pass_df = pass_df, dos_mat = dos_mat, d_mat = d_mat, rep_idx = seq_len(n), n_collapsed = 0L))
  }
  rp <- trimws(as.character(pass_df$replicate_pair_id)); rp[is.na(rp) | tolower(rp) %in% c("na", "none", "nan", "null")] <- ""
  sp <- if ("species_standardized" %in% names(pass_df)) trimws(as.character(pass_df$species_standardized)) else rep("", n)
  sp[is.na(sp)] <- ""
  grp_key <- ifelse(nzchar(rp), paste0("PAIR::", rp, "::", sp), paste0("UNIQ::", seq_len(n)))
  u_keys <- unique(grp_key)
  if (length(u_keys) == n) {
    return(list(pass_df = pass_df, dos_mat = dos_mat, d_mat = d_mat, rep_idx = seq_len(n), n_collapsed = 0L))
  }
  hq <- if ("hq_reads" %in% names(pass_df)) suppressWarnings(as.numeric(pass_df$hq_reads)) else rep(0.0, n)
  hq[!is.finite(hq)] <- 0.0
  mr <- if ("missing_genotype_rate" %in% names(pass_df)) suppressWarnings(as.numeric(pass_df$missing_genotype_rate)) else rep(0.5, n)
  mr[!is.finite(mr)] <- 1.0
  m <- length(u_keys); rep_idx <- integer(m); members_list <- vector("list", m)
  for (g in seq_len(m)) {
    mem <- which(grp_key == u_keys[g]); members_list[[g]] <- mem
    rep_idx[g] <- mem[order(-hq[mem], mr[mem], mem)[1L]]
  }
  p_out <- pass_df[rep_idx, , drop = FALSE]; rownames(p_out) <- NULL
  sids_out <- as.character(p_out$genetic_sample_id)
  dos_out <- NULL
  if (!is.null(dos_mat) && is.matrix(dos_mat) && nrow(dos_mat) == n) {
    dos_out <- matrix(NA_real_, nrow = m, ncol = ncol(dos_mat), dimnames = list(sids_out, colnames(dos_mat)))
    for (g in seq_len(m)) {
      mem <- members_list[[g]]
      dos_out[g, ] <- if (length(mem) == 1L) dos_mat[mem, ] else colMeans(dos_mat[mem, , drop = FALSE], na.rm = TRUE)
    }
    dos_out[is.nan(dos_out)] <- NA_real_
  }
  d_out <- NULL
  if (!is.null(d_mat) && is.matrix(d_mat) && nrow(d_mat) == n && ncol(d_mat) == n) {
    d_out <- matrix(0.0, nrow = m, ncol = m, dimnames = list(sids_out, sids_out))
    for (a in seq_len(m)) {
      if (a >= m) next
      for (b in (a + 1L):m) {
        sub_d <- d_mat[members_list[[a]], members_list[[b]], drop = FALSE]
        v <- mean(sub_d[is.finite(sub_d)]); if (!is.finite(v)) v <- 0.0
        d_out[a, b] <- v; d_out[b, a] <- v
      }
    }
  }
  list(pass_df = p_out, dos_mat = dos_out, d_mat = d_out, rep_idx = rep_idx, n_collapsed = as.integer(n - m))
}

format_loro_eval_audit_r <- function(y_loro, oof_pred) {
  y_c <- as.character(y_loro); valid <- !is.na(y_c) & nzchar(y_c)
  u_all <- sort(unique(y_c[valid])); u_eval <- sort(unique(y_c[valid & !is.na(oof_pred)]))
  u_skip <- setdiff(u_all, u_eval)
  list(
    n_classes_total = length(u_all), n_classes_eval = length(u_eval), n_classes_skipped = length(u_skip),
    eval_classes = u_eval, skipped_classes = u_skip,
    summary_msg = sprintf(
      "[Step 06 LORO-CV] Evaluated %d/%d reference classes (%d/%d samples); skipped %d single-individual class(es): %s",
      length(u_eval), length(u_all), sum(!is.na(oof_pred)), length(y_c), length(u_skip),
      if (length(u_skip) > 0L) paste(u_skip, collapse = ", ") else "none"
    )
  )
}

compute_beta_binom_parent_eps_r <- function(pass_df, pa, pb, is_nonref, base_eps = 0.015) {
  sp <- as.character(pass_df$species_standardized)
  rp <- if ("replicate_pair_id" %in% names(pass_df)) trimws(as.character(pass_df$replicate_pair_id)) else rep("", nrow(pass_df))
  rp[is.na(rp) | tolower(rp) %in% c("na", "none", "nan", "null")] <- ""
  count_bio <- function(tx) {
    idx <- which(!is_nonref & sp == tx); if (length(idx) == 0L) idx <- which(sp == tx)
    if (length(idx) == 0L) return(1.0)
    keys <- ifelse(nzchar(rp[idx]), rp[idx], paste0("R", idx))
    max(1.0, as.numeric(length(unique(keys))))
  }
  n_a <- count_bio(pa); n_b <- count_bio(pb)
  if (n_a >= 5.0 && n_b >= 5.0) return(base_eps)
  min(0.14, base_eps + 0.20 / (n_a + 1.0) + 0.20 / (n_b + 1.0))
}

select_diagnostic_locus_mask_r <- function(ok, delta_p, min_loci = 10L) {
  m80 <- ok & (delta_p >= 0.80)
  if (sum(m80) >= min_loci) return(list(mask = m80, threshold = 0.80))
  m60 <- ok & (delta_p >= 0.60)
  if (sum(m60) >= min_loci) return(list(mask = m60, threshold = 0.60))
  m45 <- ok & (delta_p >= 0.45)
  list(mask = m45, threshold = 0.45)
}

.write_dsuite_newick_r <- function(outgroup_tok, ingroup_toks, p_dist_mat) {
  if (length(ingroup_toks) <= 2L) {
    in_str <- paste0("(", paste(ingroup_toks, collapse = ","), ")")
  } else if (requireNamespace("ape", quietly = TRUE) && all(ingroup_toks %in% rownames(p_dist_mat))) {
    hc <- stats::hclust(stats::as.dist(p_dist_mat[ingroup_toks, ingroup_toks, drop = FALSE]), method = "average")
    ph <- ape::as.phylo(hc); ph$edge.length <- NULL
    in_str <- sub(";$", "", ape::write.tree(ph))
  } else {
    in_str <- ingroup_toks[1L]
    for (k in ingroup_toks[-1L]) in_str <- paste0("(", in_str, ",", k, ")")
  }
  paste0("(", in_str, ",", outgroup_tok, ");")
}

run_dsuite_fbranch_external_r <- function(pass_df, raw_genomics_dir, taxa_eff, outgroup, ingroups, p_dist_mat, all_samples_df = NULL) {
  if (identical(trimws(Sys.getenv("PLANTMATICS_SKIP_DSUITE", unset = "")), "1")) return(NULL)
  dsuite_bin <- if (exists("resolve_bio_binary_r", mode = "function")) resolve_bio_binary_r("Dsuite") else Sys.which("Dsuite")
  if (!nzchar(dsuite_bin) || is.null(raw_genomics_dir) || !dir.exists(raw_genomics_dir)) return(NULL)
  vcfs <- sort(list.files(raw_genomics_dir, pattern = "\\.vcf(\\.gz)?$", full.names = TRUE, recursive = TRUE, ignore.case = TRUE))
  if (length(vcfs) == 0L) return(NULL)
  ord_v <- order(ifelse(grepl("outgroup_remapped", basename(vcfs), ignore.case = TRUE), 0L, 1L), vcfs)
  vcf_path <- vcfs[ord_v[1L]]
  hdr_line <- ""
  con_v <- if (grepl("\\.gz$", vcf_path, ignore.case = TRUE)) gzfile(vcf_path, "rt") else file(vcf_path, "rt")
  tryCatch({
    while (length(ln <- readLines(con_v, n = 1L, warn = FALSE)) > 0L) {
      if (startsWith(ln, "#CHROM")) { hdr_line <- ln; break }
    }
  }, finally = close(con_v))
  if (!nzchar(hdr_line)) return(NULL)
  vcf_sids <- strsplit(hdr_line, "\t", fixed = TRUE)[[1L]][-seq_len(9L)]
  clean_v <- sub("_sorted(\\.bam)?$", "", basename(vcf_sids))
  sids_p <- as.character(pass_df$genetic_sample_id)
  m_idx <- match(clean_v, sids_p)
  ext_og_ids <- character(0); ext_og_lbl <- "Erechtites hieraciifolius"
  if (is.data.frame(all_samples_df) && nrow(all_samples_df) > 0L && "genetic_sample_id" %in% names(all_samples_df)) {
    og_r <- (if ("role_in_run" %in% names(all_samples_df)) (!is.na(all_samples_df$role_in_run) & tolower(as.character(all_samples_df$role_in_run)) == "outgroup") else rep(FALSE, nrow(all_samples_df))) |
      (if ("species_standardized" %in% names(all_samples_df)) (!is.na(all_samples_df$species_standardized) & grepl("^Erechtites", as.character(all_samples_df$species_standardized), ignore.case = TRUE)) else rep(FALSE, nrow(all_samples_df)))
    if (any(og_r)) {
      ext_og_ids <- as.character(all_samples_df$genetic_sample_id[og_r])
      sp_o <- as.character(all_samples_df$species_standardized[og_r]); sp_o <- sp_o[!is.na(sp_o) & nzchar(sp_o)]
      if (length(sp_o) > 0L) ext_og_lbl <- sp_o[1L]
    }
  }
  ext_og_mask <- (clean_v %in% ext_og_ids) | grepl("^EREHIE", clean_v, ignore.case = TRUE)
  if ((sum(!is.na(m_idx)) + sum(ext_og_mask & is.na(m_idx))) < 4L) return(NULL)
  tok_of <- function(x) gsub("[^A-Za-z0-9_.-]+", "_", trimws(as.character(x)))
  all_tx <- unique(c(outgroup, ingroups))
  tx_to_tok <- stats::setNames(vapply(all_tx, tok_of, character(1L)), all_tx)
  tok_to_tx <- stats::setNames(names(tx_to_tok), unname(tx_to_tok))
  if (any(ext_og_mask)) {
    eff_outgroup_lbl <- ext_og_lbl
    sets_sp <- ifelse(ext_og_mask, "Outgroup", ifelse(is.na(m_idx), "xxx", unname(tx_to_tok[taxa_eff[m_idx]])))
    present_in <- intersect(unname(tx_to_tok[all_tx]), unique(sets_sp))
  } else {
    eff_outgroup_lbl <- outgroup
    sets_sp <- ifelse(is.na(m_idx), "xxx", ifelse(taxa_eff[m_idx] == outgroup, "Outgroup", unname(tx_to_tok[taxa_eff[m_idx]])))
    present_in <- intersect(unname(tx_to_tok[ingroups]), unique(sets_sp))
  }
  if (!("Outgroup" %in% sets_sp) || length(present_in) < 3L) return(NULL)

  td <- tempfile("dsuite_run_"); dir.create(td, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(td, recursive = TRUE, force = TRUE), add = TRUE)
  sets_p <- file.path(td, "SETS.txt"); tree_p <- file.path(td, "species.nwk"); pref_p <- file.path(td, "ds")
  writeLines(paste(vcf_sids, sets_sp, sep = "\t"), sets_p)
  p_tok_mat <- p_dist_mat
  if (is.matrix(p_tok_mat)) dimnames(p_tok_mat) <- list(unname(tx_to_tok[rownames(p_tok_mat)]), unname(tx_to_tok[colnames(p_tok_mat)]))
  writeLines(.write_dsuite_newick_r("Outgroup", present_in, p_tok_mat), tree_p)
  dt_out <- tryCatch(suppressWarnings(system2(dsuite_bin, c("Dtrios", "-t", tree_p, "-k", "40", "-o", pref_p, vcf_path, sets_p), stdout = TRUE, stderr = TRUE)), error = function(e) NULL)
  tree_txt <- paste0(pref_p, "_tree.txt")
  dt_rc <- attr(dt_out, "status")
  if (is.null(dt_out) || (!is.null(dt_rc) && !identical(as.integer(dt_rc), 0L)) || !file.exists(tree_txt)) {
    warning(sprintf("[Step 06 Dsuite] Dtrios fallback (rc=%s, file=%s): %s", if (is.null(dt_rc)) "NA" else as.character(dt_rc), basename(vcf_path), paste(utils::tail(as.character(dt_out), 3L), collapse = " | ")))
    return(NULL)
  }
  dt_df <- tryCatch(utils::read.delim(tree_txt, stringsAsFactors = FALSE, check.names = FALSE), error = function(e) NULL)
  if (is.null(dt_df) || nrow(dt_df) == 0L || !all(c("P1", "P2", "P3", "Dstatistic", "Z-score", "f4-ratio") %in% names(dt_df))) return(NULL)

  fb_raw <- tryCatch(suppressWarnings(system2(dsuite_bin, c("Fbranch", "-p", "0.05", tree_p, tree_txt), stdout = TRUE, stderr = FALSE)), error = function(e) character(0))
  fb_map <- list()
  if (length(fb_raw) >= 2L) {
    fb_df_ext <- tryCatch(utils::read.delim(text = paste(fb_raw, collapse = "\n"), stringsAsFactors = FALSE, check.names = FALSE), error = function(e) NULL)
    if (!is.null(fb_df_ext) && ncol(fb_df_ext) >= 3L) {
      b_col <- names(fb_df_ext)[2L]; don_cols <- names(fb_df_ext)[-c(1L, 2L)]
      for (ri in seq_len(nrow(fb_df_ext))) {
        br_lbl <- trimws(as.character(fb_df_ext[[b_col]][ri]))
        if (!(br_lbl %in% names(tok_to_tx))) next
        for (dc in don_cols) {
          fv <- suppressWarnings(as.numeric(fb_df_ext[[dc]][ri]))
          if (is.finite(fv) && dc %in% names(tok_to_tx)) fb_map[[paste0(br_lbl, "||", dc)]] <- max(0.0, min(1.0, fv))
        }
      }
    }
  }
  rows <- lapply(seq_len(nrow(dt_df)), function(ri) {
    p1k <- as.character(dt_df$P1[ri]); p2k <- as.character(dt_df$P2[ri]); p3k <- as.character(dt_df$P3[ri])
    if (!all(c(p1k, p2k, p3k) %in% names(tok_to_tx))) return(NULL)
    d_v <- suppressWarnings(as.numeric(dt_df$Dstatistic[ri])); z_v <- suppressWarnings(as.numeric(dt_df[["Z-score"]][ri]))
    f4_v <- suppressWarnings(as.numeric(dt_df[["f4-ratio"]][ri]))
    if (!is.finite(d_v) || !is.finite(z_v)) return(NULL)
    fb_k <- fb_map[[paste0(p2k, "||", p3k)]]
    fb_v <- if (!is.null(fb_k) && is.finite(fb_k)) fb_k else if (abs(z_v) >= 2.0 && is.finite(f4_v)) max(0.0, min(1.0, f4_v)) else 0.0
    if (!is.finite(fb_v) || fb_v <= 1e-6) fb_v <- 0.0
    data.frame(
      recipient_taxon = unname(tok_to_tx[p2k]), donor_taxon = unname(tok_to_tx[p3k]), sister_p1 = unname(tok_to_tx[p1k]),
      outgroup_o = eff_outgroup_lbl, d_stat = round(abs(d_v), 4), jackknife_z = round(abs(z_v), 3),
      f_branch_fb = round(fb_v, 4), polarization_source = "Dsuite_Dtrios_Fbranch", stringsAsFactors = FALSE
    )
  })
  out_df <- do.call(rbind, Filter(Negate(is.null), rows))
  if (is.null(out_df) || nrow(out_df) == 0L) return(NULL)
  message(sprintf("[Step 06 Introgression] Executed Dsuite Dtrios+Fbranch on %s (%d trios, outgroup=%s).", basename(vcf_path), nrow(out_df), eff_outgroup_lbl))
  out_df
}

compute_partial_rda_landscape_r <- function(eco_mat, lat, lon, d_geno_sub, species_vec = NULL, min_localities = 10L) {
  na_res <- list(r2_spatial = NA_real_, r2_nonspatial = NA_real_, method = "insufficient_single_species_localities")
  n <- nrow(d_geno_sub)
  if (!requireNamespace("vegan", quietly = TRUE) || n < as.integer(min_localities)) return(na_res)
  use_idx <- seq_len(n)
  if (!is.null(species_vec) && length(species_vec) == n) {
    sp_c <- trimws(as.character(species_vec)); sp_c[is.na(sp_c)] <- ""
    u_sp <- unique(sp_c[nzchar(sp_c)])
    if (length(u_sp) >= 2L) {
      tab_sp <- sort(table(sp_c[nzchar(sp_c)]), decreasing = TRUE)
      if (as.integer(tab_sp[1L]) < as.integer(min_localities)) return(na_res)
      use_idx <- which(sp_c == names(tab_sp)[1L])
    }
  }
  loc_keys <- sprintf("%.4f_%.4f", round(lat[use_idx], 4), round(lon[use_idx], 4))
  if (length(unique(loc_keys)) < as.integer(min_localities)) return(na_res)
  d_sub <- d_geno_sub[use_idx, use_idx, drop = FALSE]
  pco <- tryCatch(stats::cmdscale(stats::as.dist(d_sub), k = min(6L, length(use_idx) - 2L), eig = TRUE), error = function(e) NULL)
  if (is.null(pco) || !is.matrix(pco$points) || ncol(pco$points) < 1L) return(na_res)
  Y <- pco$points[, seq_len(min(ncol(pco$points), max(1L, sum(pco$eig > 1e-8)))), drop = FALSE]
  d_geo_sub <- if (exists("packera_haversine_km", mode = "function")) {
    packera_haversine_km(lat[use_idx], lon[use_idx], pairwise = TRUE, earth_radius_km = 6371.0088)
  } else as.matrix(stats::dist(cbind(lon[use_idx], lat[use_idx])))
  pcnm_obj <- tryCatch(vegan::pcnm(stats::as.dist(d_geo_sub)), error = function(e) NULL)
  if (is.null(pcnm_obj) || is.null(pcnm_obj$vectors)) return(na_res)
  S_mat <- as.matrix(pcnm_obj$vectors); k_s <- min(ncol(S_mat), max(1L, floor(length(use_idx) / 3L)))
  S_df <- as.data.frame(S_mat[, seq_len(k_s), drop = FALSE])
  names(S_df) <- paste0("dbMEM", seq_len(ncol(S_df)))

  r2_sp_only <- tryCatch({
    fit_s <- vegan::rda(Y ~ ., data = S_df)
    as.numeric(vegan::RsquareAdj(fit_s)$adj.r.squared)
  }, error = function(e) NA_real_)
  r2_sp_clean <- if (is.finite(r2_sp_only)) max(0.0, min(1.0, r2_sp_only)) else NA_real_

  if (is.null(eco_mat) || !is.matrix(eco_mat) || ncol(eco_mat) == 0L) {
    return(list(r2_spatial = r2_sp_clean, r2_nonspatial = NA_real_, method = "vegan_rda_dbMEM_spatial_only"))
  }
  E_raw <- eco_mat[use_idx, , drop = FALSE]
  keep_e <- apply(E_raw, 2L, function(v) sum(is.finite(v)) >= max(4L, ceiling(0.75 * length(v))) && isTRUE(stats::sd(v, na.rm = TRUE) > 1e-8))
  if (!any(keep_e)) return(list(r2_spatial = r2_sp_clean, r2_nonspatial = NA_real_, method = "vegan_rda_dbMEM_spatial_only"))
  E_use <- E_raw[, keep_e, drop = FALSE]
  for (j in seq_len(ncol(E_use))) {
    v <- E_use[, j]; v[!is.finite(v)] <- stats::median(v[is.finite(v)])
    E_use[, j] <- (v - mean(v)) / max(1e-8, stats::sd(v))
  }
  E_df <- as.data.frame(E_use)
  while (ncol(E_df) > 1L) {
    vifs <- tryCatch(vegan::vif.cca(vegan::rda(Y ~ ., data = E_df)), error = function(e) numeric(0))
    if (length(vifs) == 0L || !any(is.finite(vifs) & vifs > 10.0)) break
    drop_nm <- names(which.max(vifs))
    if (is.null(drop_nm) || !(drop_nm %in% names(E_df))) break
    E_df[[drop_nm]] <- NULL
  }
  max_e <- max(1L, length(use_idx) - ncol(S_df) - 2L)
  if (ncol(E_df) > max_e) E_df <- E_df[, seq_len(max_e), drop = FALSE]
  r2_env_given_sp <- tryCatch({
    fit_p <- vegan::rda(Y, E_df, S_df)
    as.numeric(vegan::RsquareAdj(fit_p)$adj.r.squared)
  }, error = function(e) NA_real_)
  r2_sp_given_env <- tryCatch({
    fit_sp <- vegan::rda(Y, S_df, E_df)
    as.numeric(vegan::RsquareAdj(fit_sp)$adj.r.squared)
  }, error = function(e) r2_sp_clean)
  list(
    r2_spatial = if (is.finite(r2_sp_given_env)) max(0.0, min(1.0, r2_sp_given_env)) else r2_sp_clean,
    r2_nonspatial = if (is.finite(r2_env_given_sp)) max(0.0, min(1.0, r2_env_given_sp)) else NA_real_,
    method = "vegan_partial_rda_dbMEM_vif10"
  )
}
