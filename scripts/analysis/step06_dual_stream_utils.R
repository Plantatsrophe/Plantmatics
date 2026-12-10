# ==============================================================================
# Module: scripts/analysis/step06_dual_stream_utils.R
# Project: Plantmatics | Affiliation: UNC-Chapel Hill Herbarium (NCU)
#
# Description:
#   Step 06 Genomic Dual-Stream engine:
#     1. Spatial IBD Null Gate (`gate_admixture_k_against_spatial_ibd_r`):
#        Gates intraspecific Stream B K >= 2 clusters using Clarke et al. (2002)
#        MLPE node-penalized AICc (delta_AICc >= 2.0, beta_barrier > 0) paired
#        with B = 199 Wagner & Dray (2015) Moran Spectral Randomization (MSR)
#        draws (p_IBD < 0.05); pure smooth IBD clines collapse to K = 1
#        (`Continuous_IBD_Cline`).
#     2. Confirmatory Stream A Hypothesis Builder
#        (`build_step06_stream_a_hypotheses_r`): Derives strictly non-genomic
#        voucher-intrinsic hypotheses (verified Biological Allopatry, empirical
#        C1/C2 cytotypes, heterotypic basionyms) for full-locus MSC gdi.
#     3. Dual-Stream Coalescent Bridge (`run_step06_dual_stream_coalescent_r`):
#        Invokes `step06_coalescent_delimitation.py` with `--stream-a-csv` and
#        extracts confirmatory Stream A + 2-fold contig-split Stream B OOF gdi.
# ==============================================================================

if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)

.s06_ds_source <- function(rel_path, fn_name) {
  if (exists(fn_name, mode = "function")) return(invisible(TRUE))
  if (exists("packera_source_once", mode = "function")) return(packera_source_once(rel_path, fn_name, optional = TRUE))
  if (file.exists(rel_path)) { source(rel_path); return(invisible(TRUE)) }
  invisible(FALSE)
}

.s06_ds_source("scripts/analysis/step06_msr_mlpe_utils.R", "fit_mlpe_gls_r")
.s06_ds_source("scripts/analysis/step05_mst_disjunction_utils.R", "compute_geographic_disjunction_audit")

.s06_ds_resolve_coords <- function(df, db_path = "") {
  n <- nrow(df)
  lat <- if ("decimalLatitude" %in% names(df)) suppressWarnings(as.numeric(df$decimalLatitude)) else rep(NA_real_, n)
  lon <- if ("decimalLongitude" %in% names(df)) suppressWarnings(as.numeric(df$decimalLongitude)) else rep(NA_real_, n)
  miss <- !is.finite(lat) | !is.finite(lon)
  if (any(miss) && ("catalogNumber" %in% names(df)) && nzchar(db_path) && file.exists(db_path) &&
      requireNamespace("DBI", quietly = TRUE) && requireNamespace("RSQLite", quietly = TRUE)) {
    cats <- trimws(as.character(df$catalogNumber[miss])); cats <- unique(cats[!is.na(cats) & nzchar(cats)])
    if (length(cats) > 0L) {
      conn <- tryCatch(DBI::dbConnect(RSQLite::SQLite(), db_path, flags = RSQLite::SQLITE_RO, synchronous = NULL), error = function(e) NULL)
      if (!is.null(conn)) {
        on.exit(tryCatch(DBI::dbDisconnect(conn), error = function(e) NULL), add = TRUE)
        q_c <- paste(vapply(cats, function(s) as.character(DBI::dbQuoteString(conn, s)), character(1)), collapse = ", ")
        v_xy <- tryCatch(DBI::dbGetQuery(conn, sprintf("SELECT catalogNumber, decimalLatitude, decimalLongitude FROM vouchers WHERE catalogNumber IN (%s);", q_c)), error = function(e) data.frame())
        if (nrow(v_xy) > 0L) {
          mt <- match(trimws(as.character(df$catalogNumber)), trimws(as.character(v_xy$catalogNumber)))
          ok <- miss & !is.na(mt)
          lat[ok] <- suppressWarnings(as.numeric(v_xy$decimalLatitude[mt[ok]]))
          lon[ok] <- suppressWarnings(as.numeric(v_xy$decimalLongitude[mt[ok]]))
        }
      }
    }
  }
  list(lat = lat, lon = lon)
}

.s06_ds_pair_euclid_ut <- function(M, iu, ju) {
  diff_m <- M[iu, , drop = FALSE] - M[ju, , drop = FALSE]
  sqrt(pmax(0.0, rowSums(diff_m * diff_m))) / sqrt(2.0)
}

.s06_ds_zscore <- function(v) {
  s <- stats::sd(v, na.rm = TRUE)
  if (!is.finite(s) || s <= 1e-12) rep(0.0, length(v)) else (v - mean(v, na.rm = TRUE)) / s
}

gate_admixture_k_against_spatial_ibd_r <- function(
  pass_ord, d_ord, clus_ord, q_mat_ord, best_k,
  db_path = "", n_perm = 199L, seed = 202611L
) {
  base_res <- list(
    gated = FALSE, collapsed_to_k1 = FALSE, best_k = as.integer(best_k),
    clus_ord = clus_ord, q_mat_ord = q_mat_ord, delta_aicc = NA_real_,
    beta_barrier = NA_real_, msr_ibd_p = NA_real_, status = "Not_Evaluated"
  )
  if (!is.finite(best_k) || as.integer(best_k) < 2L || nrow(pass_ord) < 6L || length(unique(clus_ord)) < 2L) {
    return(base_res)
  }
  df_use <- pass_ord; d_use <- as.matrix(d_ord); cl_use <- as.integer(clus_ord)
  if (exists("collapse_bio_replicates_step06", mode = "function")) {
    col_r <- collapse_bio_replicates_step06(df_use, d_mat = d_use)
    if (!is.null(col_r) && col_r$n_collapsed > 0L) {
      keep_m <- match(col_r$pass_df$genetic_sample_id, df_use$genetic_sample_id)
      df_use <- col_r$pass_df; d_use <- col_r$d_mat; cl_use <- cl_use[keep_m]
    }
  }
  xy <- .s06_ds_resolve_coords(df_use, db_path = db_path)
  valid_idx <- if (exists(".filter_step06_valid_geo_idx", mode = "function")) {
    .filter_step06_valid_geo_idx(df_use, xy$lat, xy$lon, db_path = db_path)
  } else {
    which(is.finite(xy$lat) & is.finite(xy$lon) & !(abs(xy$lat) < 1e-4 & abs(xy$lon) < 1e-4))
  }
  if (length(valid_idx) < 6L) { base_res$status <- "Insufficient_Spatial_Coverage"; return(base_res) }
  cl_sub <- cl_use[valid_idx]
  cl_tab <- table(cl_sub)
  if (length(cl_tab) < 2L || sum(cl_tab >= 2L) < 2L) {
    base_res$status <- "Insufficient_Georef_Cluster_Size"; return(base_res)
  }
  lat_s <- xy$lat[valid_idx]; lon_s <- xy$lon[valid_idx]; m <- length(valid_idx)
  d_geo <- if (exists("packera_haversine_km", mode = "function")) {
    packera_haversine_km(lat_s, lon_s, pairwise = TRUE, earth_radius_km = 6371.0088)
  } else {
    as.matrix(stats::dist(cbind(lon_s, lat_s))) * 111.0
  }
  diag(d_geo) <- 0.0
  if (!any(is.finite(d_geo)) || max(d_geo, na.rm = TRUE) <= 1.0) {
    base_res$status <- "Zero_Spatial_Extent"; return(base_res)
  }
  d_gen <- d_use[valid_idx, valid_idx, drop = FALSE]
  ut <- upper.tri(d_gen); ut_rc <- which(ut, arr.ind = TRUE)
  iu <- ut_rc[, 1L]; ju <- ut_rc[, 2L]
  y_gen <- as.numeric(d_gen[ut])
  if (any(!is.finite(y_gen)) || stats::sd(y_gen) <= 1e-12) {
    base_res$status <- "Degenerate_Genetic_Distance"; return(base_res)
  }
  x_geo <- .s06_ds_zscore(log1p(pmax(0.0, as.numeric(d_geo[ut]))))
  u_cl <- sort(unique(cl_sub))
  G_oh <- matrix(0.0, nrow = m, ncol = length(u_cl))
  for (ki in seq_along(u_cl)) G_oh[cl_sub == u_cl[ki], ki] <- 1.0
  G_c <- scale(G_oh, center = TRUE, scale = FALSE)
  x_bar_raw <- .s06_ds_pair_euclid_ut(G_c, iu, ju)
  x_bar <- .s06_ds_zscore(x_bar_raw)

  X_ibd <- cbind(Intercept = 1.0, log_geo = x_geo)
  X_bar <- cbind(Intercept = 1.0, log_geo = x_geo, barrier = x_bar)
  fit_0 <- fit_mlpe_gls_r(X_ibd, y_gen, iu, ju, m)
  fit_1 <- fit_mlpe_gls_r(X_bar, y_gen, iu, ju, m)
  delta_aicc <- as.numeric(fit_0$aicc_node - fit_1$aicc_node)
  beta_bar <- as.numeric(fit_1$beta["barrier"])

  msr_b <- build_msr_spatial_basis_r(d_geo)
  msr_p <- NA_real_
  if (!is.null(msr_b)) {
    nb <- max(19L, as.integer(n_perm))
    msr_dr <- precompute_msr_draws_r(msr_b, nb, seed = seed)
    rho_fix <- fit_0$rho
    fit_1_fix <- fit_mlpe_gls_r(X_bar, y_gen, iu, ju, m, fixed_rho = rho_fix)
    obs_stat <- if (is.finite(fit_1_fix$beta["barrier"]) && as.numeric(fit_1_fix$beta["barrier"]) > 0.0) {
      max(0.0, as.numeric(fit_1_fix$loglik - fit_0$loglik))
    } else 0.0
    eval_chunk <- function(idx_v) {
      cnt <- 0L
      for (b in idx_v) {
        G_star <- apply_msr_draw_r(G_c, msr_b, msr_dr, b)
        xb_s <- .s06_ds_zscore(.s06_ds_pair_euclid_ut(G_star, iu, ju))
        if (!any(abs(xb_s) > 1e-10)) next
        fb <- tryCatch(fit_mlpe_gls_r(cbind(Intercept = 1.0, log_geo = x_geo, barrier = xb_s), y_gen, iu, ju, m, fixed_rho = rho_fix), error = function(e) NULL)
        if (!is.null(fb) && is.finite(fb$beta["barrier"]) && as.numeric(fb$beta["barrier"]) > 0.0) {
          st_b <- max(0.0, as.numeric(fb$loglik - fit_0$loglik))
          if (st_b >= obs_stat - 1e-12) cnt <- cnt + 1L
        }
      }
      cnt
    }
    nw <- if (nb >= 49L && exists("packera_mclapply", mode = "function") && exists("resolve_packera_workers", mode = "function")) {
      resolve_packera_workers(64L, ceiling(nb / 25L))
    } else 1L
    ge_c <- if (nw > 1L) Reduce("+", packera_mclapply(parallel::splitIndices(nb, nw), eval_chunk, mc.cores = nw)) else eval_chunk(seq_len(nb))
    msr_p <- (as.numeric(ge_c) + 1.0) / (as.numeric(nb) + 1.0)
  }

  passes <- is.finite(delta_aicc) && delta_aicc >= 2.0 && is.finite(beta_bar) && beta_bar > 0.0 && is.finite(msr_p) && msr_p < 0.05
  if (!passes) {
    q1 <- matrix(1.0, nrow = nrow(pass_ord), ncol = 1L, dimnames = list(rownames(q_mat_ord), "Ancestry_K1"))
    return(list(
      gated = TRUE, collapsed_to_k1 = TRUE, best_k = 1L, clus_ord = rep(1L, nrow(pass_ord)), q_mat_ord = q1,
      delta_aicc = round(delta_aicc, 4), beta_barrier = round(beta_bar, 4),
      msr_ibd_p = round(msr_p, 4), status = "Continuous_IBD_Cline"
    ))
  }
  list(
    gated = TRUE, collapsed_to_k1 = FALSE, best_k = as.integer(best_k), clus_ord = clus_ord, q_mat_ord = q_mat_ord,
    delta_aicc = round(delta_aicc, 4), beta_barrier = round(beta_bar, 4),
    msr_ibd_p = round(msr_p, 4), status = "Discrete_Genetic_Barrier_Passed"
  )
}

build_step06_stream_a_hypotheses_r <- function(
  pass_df, focal_taxon = "", db_path = "", env_dir = "data/environmental",
  out_csv = "", demo = FALSE
) {
  if (is.null(pass_df) || nrow(pass_df) < 4L) return("")
  foc_trim <- trimws(as.character(focal_taxon))
  sub_idx <- if (nzchar(foc_trim) && ("species_standardized" %in% names(pass_df))) {
    which(tolower(trimws(as.character(pass_df$species_standardized))) == tolower(foc_trim))
  } else seq_len(nrow(pass_df))
  if (length(sub_idx) < 4L) return("")
  sub_df <- pass_df[sub_idx, , drop = FALSE]
  rep_key <- if ("replicate_pair_id" %in% names(sub_df)) {
    rk <- trimws(as.character(sub_df$replicate_pair_id))
    ifelse(is.na(rk) | !nzchar(rk), as.character(sub_df$genetic_sample_id), rk)
  } else as.character(sub_df$genetic_sample_id)

  rows_list <- list()
  add_family <- function(fam_name, grp_vec) {
    gv <- trimws(as.character(grp_vec)); gv[is.na(gv)] <- ""
    ok <- nzchar(gv)
    if (sum(ok) < 4L) return(invisible(NULL))
    bio_counts <- tapply(rep_key[ok], gv[ok], function(x) length(unique(x)))
    valid_g <- names(bio_counts[bio_counts >= 2L])
    if (length(valid_g) < 2L) return(invisible(NULL))
    keep <- ok & (gv %in% valid_g)
    rows_list[[length(rows_list) + 1L]] <<- data.frame(
      genetic_sample_id = as.character(sub_df$genetic_sample_id[keep]),
      hypothesis_family = rep(fam_name, sum(keep)),
      hypothesis_group = gv[keep],
      stringsAsFactors = FALSE
    )
  }

  # 1. Verified Scale-Free Biological Allopatry sectors
  xy <- .s06_ds_resolve_coords(sub_df, db_path = db_path)
  if (sum(is.finite(xy$lat) & is.finite(xy$lon)) >= 4L && exists("compute_geographic_disjunction_audit", mode = "function")) {
    geo_df <- data.frame(
      catalogNumber = as.character(sub_df$genetic_sample_id),
      species_standardized = if (nzchar(foc_trim)) foc_trim else as.character(sub_df$species_standardized),
      decimalLatitude = xy$lat, decimalLongitude = xy$lon, stringsAsFactors = FALSE
    )
    disj <- tryCatch(compute_geographic_disjunction_audit(geo_df, env_dir = env_dir, demo = demo), error = function(e) NULL)
    if (!is.null(disj) && isTRUE(disj$has_disjunction) && length(disj$sector_labels) == nrow(sub_df)) {
      add_family("biological_allopatry", paste0("Allopatry_", disj$sector_labels))
    }
  }

  # 2. Empirical C1/C2 voucher cytotypes
  pl_vec <- rep("", nrow(sub_df))
  for (pcol in c("voucher_ploidy_level", "ploidy_level")) {
    if (pcol %in% names(sub_df)) {
      pv <- trimws(as.character(sub_df[[pcol]]))
      tier_ok <- if ("ploidy_confidence_tier" %in% names(sub_df)) {
        toupper(trimws(as.character(sub_df$ploidy_confidence_tier))) %in% c("C1", "C2", "DIRECT_COUNT", "EMPIRICAL")
      } else rep(TRUE, nrow(sub_df))
      take <- !nzchar(pl_vec) & !is.na(pv) & nzchar(pv) & tier_ok & grepl("^[0-9]+x?$", tolower(pv))
      pl_vec[take] <- paste0("Cytotype_", sub("x$", "", tolower(pv[take])), "x")
    }
  }
  add_family("cytotype_c1_c2", pl_vec)

  # 3. Heterotypic basionym concepts
  if ("typified_basionym" %in% names(sub_df)) {
    bs <- trimws(as.character(sub_df$typified_basionym)); bs[is.na(bs)] <- ""
    bs_clean <- gsub("[^A-Za-z0-9_]+", "_", bs); bs_clean <- gsub("^_+|_+$", "", bs_clean)
    is_het <- if ("concept_synonymy_status" %in% names(sub_df)) {
      !grepl("homotypic", tolower(as.character(sub_df$concept_synonymy_status)))
    } else rep(TRUE, nrow(sub_df))
    bs_lbl <- ifelse(nzchar(bs_clean) & is_het, paste0("Basionym_", bs_clean), "")
    add_family("heterotypic_basionym", bs_lbl)
  }

  # 4. Recognized infraspecific taxa (>= 2 biological replicates per variety/subspecies)
  if ("infraspecific_taxon" %in% names(sub_df)) {
    iv <- trimws(as.character(sub_df$infraspecific_taxon))
    iv[is.na(iv) | toupper(iv) %in% c("", "NA", "NAN", "NONE", "NULL", "UNKNOWN")] <- ""
    iv_clean <- gsub("[^A-Za-z0-9_]+", "_", iv); iv_clean <- gsub("^_+|_+$", "", iv_clean)
    add_family("recognized_infraspecific", ifelse(nzchar(iv_clean), paste0("Infra_", iv_clean), ""))
  }

  if (length(rows_list) == 0L || !nzchar(out_csv)) return("")
  out_df <- do.call(rbind, rows_list)
  dir.create(dirname(out_csv), recursive = TRUE, showWarnings = FALSE)
  tmp_p <- sprintf("%s.%d.tmp", out_csv, Sys.getpid())
  utils::write.csv(out_df, tmp_p, row.names = FALSE)
  file.rename(tmp_p, out_csv)
  out_csv
}

run_step06_dual_stream_coalescent_r <- function(
  pass_df, dos_mat, gen_cluster, samples_csv, dosage_tsv, raw_geno_dir, out_dir, opts,
  db_path = "", env_dir = "data/environmental"
) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  pid <- Sys.getpid()
  cl_tmp <- file.path(out_dir, sprintf("parsed_genomic_clusters_%d.tmp.csv", pid))
  ld_dos_tmp <- file.path(out_dir, sprintf("ld_thinned_dosage_%d.tmp.tsv", pid))
  sa_csv <- file.path(out_dir, "parsed_genomic_stream_a_hypotheses.csv")
  utils::write.csv(data.frame(genetic_sample_id = pass_df$genetic_sample_id, genetic_cluster = gen_cluster, stringsAsFactors = FALSE), cl_tmp, row.names = FALSE)
  dos_for_coal <- dosage_tsv
  if (is.matrix(dos_mat) && nrow(dos_mat) > 0L && ncol(dos_mat) > 0L) {
    readr::write_tsv(cbind(data.frame(genetic_sample_id = rownames(dos_mat), stringsAsFactors = FALSE), as.data.frame(dos_mat, check.names = FALSE)), ld_dos_tmp, na = "")
    dos_for_coal <- ld_dos_tmp
  }
  foc_str <- trimws(as.character(opts[["focal-taxon"]]))
  sa_written <- build_step06_stream_a_hypotheses_r(pass_df, focal_taxon = foc_str, db_path = db_path, env_dir = env_dir, out_csv = sa_csv, demo = isTRUE(opts$demo))

  py_bin <- if (file.exists(".venv/bin/python")) ".venv/bin/python" else Sys.which("python3")
  coal_script <- "scripts/analysis/step06_coalescent_delimitation.py"
  if (nzchar(py_bin) && file.exists(coal_script)) {
    cb_env <- suppressWarnings(as.integer(Sys.getenv("PLANTMATICS_COALESCENT_BOOT_CAP", unset = "")))
    cb_str <- if (is.finite(cb_env) && cb_env >= 5L) as.character(cb_env) else "250"
    c_args <- c(shQuote(coal_script), "--genomics-dir", shQuote(raw_geno_dir), "--out-dir", shQuote(out_dir), "--parsed-samples", shQuote(samples_csv), "--dosage-tsv", shQuote(dos_for_coal), "--cluster-csv", shQuote(cl_tmp), "--gdi-source", "nextrad_msc", "--n-boot", cb_str)
    if (nzchar(foc_str)) c_args <- c(c_args, "--focal-taxon", shQuote(foc_str))
    if (isTRUE(opts[["intraspecific-mode"]])) c_args <- c(c_args, "--intraspecific-mode")
    if (nzchar(sa_written) && file.exists(sa_written)) c_args <- c(c_args, "--stream-a-csv", shQuote(sa_written))
    tryCatch(system2(py_bin, args = c_args, stdout = TRUE, stderr = TRUE), error = function(e) warning("[Step 06 Coalescent] ", e$message))
  }
  unlink(c(cl_tmp, ld_dos_tmp))

  gdi_samp_csv <- file.path(out_dir, "coalescent_gdi_samples.csv")
  gdi_tax_csv <- file.path(out_dir, "coalescent_gdi_delimitation.csv")
  gdi_df <- if (file.exists(gdi_tax_csv)) utils::read.csv(gdi_tax_csv, stringsAsFactors = FALSE) else data.frame()
  gdi_s_df <- if (file.exists(gdi_samp_csv)) utils::read.csv(gdi_samp_csv, stringsAsFactors = FALSE) else data.frame()
  n <- nrow(pass_df)
  ext_num <- function(col_nm) {
    out <- rep(NA_real_, n)
    if (nrow(gdi_s_df) > 0L && "genetic_sample_id" %in% names(gdi_s_df) && col_nm %in% names(gdi_s_df)) {
      gm <- match(pass_df$genetic_sample_id, gdi_s_df$genetic_sample_id)
      out <- suppressWarnings(as.numeric(gdi_s_df[[col_nm]][gm]))
    }
    out
  }
  list(
    gdi_df = gdi_df, gdi_s_df = gdi_s_df,
    gdi_vec = ext_num("coalescent_gdi"), bf_vec = ext_num("bpp_introgression_bf"),
    stream_a_gdi_vec = ext_num("geno_stream_a_gdi"),
    stream_b_oof_gdi_vec = ext_num("geno_stream_b_contig_oof_gdi"),
    contig_split_ari_vec = ext_num("geno_contig_split_ari")
  )
}
