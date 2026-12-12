#!/usr/bin/env Rscript
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/synthesis/triage/step07_stream_a_reconcile_utils.R
# Project: Plantmatics Integrative Morphometrics and Phylogenomics Pipeline (NCU)
# Description:
#   Post-join confirmatory cross-modal Stream A Nunes-Pearson ecological testing
#   and Hubert-Arabie Adjusted Rand Index (stream_ab_ari) reconciliation executed
#   after Morph (03->04), Eco (05), and Geno (06) modality branches join in Step 07
#   and Stage 6. Dispatches across candidate partitions via plantmatics_par_lapply()
#   with per-item deterministic seeds for 1-vs-N bit-exact parity.
# Pure POSIX ERE compliant (zero Perl escapes).
# ==============================================================================

if (!exists("clean_nonempty_chr_r", mode = "function") && file.exists("plantmatics/core/r_bridge/db_r_common_utils.R")) {
  source("plantmatics/core/r_bridge/db_r_common_utils.R")
}
if (!exists("run_nunes_pearson_biogeographic_null", mode = "function") && file.exists("plantmatics/ecology/niche_and_sdm/step05_nunes_pearson_null.R")) {
  source("plantmatics/ecology/niche_and_sdm/step05_nunes_pearson_null.R")
}

.s07_sa_nz <- function(x) {
  if (exists("clean_nonempty_chr_r", mode = "function")) return(clean_nonempty_chr_r(x))
  out <- trimws(as.character(x)); out[is.na(out) | tolower(out) %in% c("na", "nan", "none", "null")] <- ""; out
}

.compute_hubert_arabie_ari_s07 <- function(a, b) {
  ok <- !is.na(a) & nzchar(a) & !is.na(b) & nzchar(b)
  if (sum(ok) < 4L) return(NA_real_)
  tab <- table(a[ok], b[ok])
  if (nrow(tab) < 2L || ncol(tab) < 2L) return(NA_real_)
  n <- sum(tab)
  c2 <- function(v) sum(as.numeric(v) * (as.numeric(v) - 1.0) * 0.5)
  sum_ij <- c2(tab); sum_i <- c2(rowSums(tab)); sum_j <- c2(colSums(tab)); tot <- c2(n)
  if (!is.finite(tot) || tot <= 0.0) return(NA_real_)
  exp_idx <- (sum_i * sum_j) / tot
  max_idx <- 0.5 * (sum_i + sum_j)
  denom <- max_idx - exp_idx
  if (!is.finite(denom) || abs(denom) < 1e-12) return(0.0)
  round((sum_ij - exp_idx) / denom, 4)
}

.collect_post_join_bio_partitions_s07 <- function(df, min_n = 5L) {
  n <- nrow(df)
  cands <- list()
  if (any(c("coancestry_cluster", "genetic_cluster") %in% names(df))) {
    gc_raw <- if ("coancestry_cluster" %in% names(df)) .s07_sa_nz(df$coancestry_cluster) else .s07_sa_nz(df$genetic_cluster)
    gc_ok <- ifelse(nzchar(gc_raw) & !(tolower(gc_raw) %in% c("unknown", "unassigned")), gc_raw, "")
    tab_g <- table(gc_ok[nzchar(gc_ok)])
    if (sum(tab_g >= min_n) >= 2L) {
      keep_g <- names(tab_g[tab_g >= min_n])
      cands[[length(cands) + 1L]] <- list(source = "Step06_Geno_Clades", labels = ifelse(gc_ok %in% keep_g, gc_ok, NA_character_))
    }
  }
  if ("infraspecific_taxon" %in% names(df)) {
    inf_raw <- .s07_sa_nz(df$infraspecific_taxon)
    inf_ok <- ifelse(nzchar(inf_raw) & grepl("(var\\.|subsp\\.|ssp\\.)", inf_raw, ignore.case = TRUE), inf_raw, "")
    tab_i <- table(inf_ok[nzchar(inf_ok)])
    if (sum(tab_i >= min_n) >= 2L) {
      keep_i <- names(tab_i[tab_i >= min_n])
      cands[[length(cands) + 1L]] <- list(source = "Infraspecific_Taxon", labels = ifelse(inf_ok %in% keep_i, inf_ok, NA_character_))
    }
  }
  if ("gmm_cluster" %in% names(df)) {
    gmm_v <- suppressWarnings(as.integer(df$gmm_cluster))
    tab_m <- table(gmm_v[is.finite(gmm_v) & gmm_v >= 1L])
    if (sum(tab_m >= min_n) >= 2L) {
      keep_m <- as.integer(names(tab_m[tab_m >= min_n]))
      cands[[length(cands) + 1L]] <- list(source = "Step04_Morph_GMM", labels = ifelse(gmm_v %in% keep_m, paste0("Morphotype_K", gmm_v), NA_character_))
    }
  }
  if ("cytogeo_deme_id" %in% names(df)) {
    cy_raw <- .s07_sa_nz(df$cytogeo_deme_id)
    tab_c <- table(cy_raw[nzchar(cy_raw)])
    if (sum(tab_c >= min_n) >= 2L) {
      keep_c <- names(tab_c[tab_c >= min_n])
      cands[[length(cands) + 1L]] <- list(source = "Cytogeographic_Gigas_Priors", labels = ifelse(cy_raw %in% keep_c, cy_raw, NA_character_))
    }
  }
  cands
}

reconcile_post_join_stream_a_r <- function(df, min_n = 5L, B = 59L, seed = 42L, force = FALSE) {
  if (!is.data.frame(df) || nrow(df) < 10L) return(df)
  n <- nrow(df)
  has_sa_p <- ("stream_a_nunes_p" %in% names(df)) && any(is.finite(suppressWarnings(as.numeric(df$stream_a_nunes_p))))
  has_ari <- ("stream_ab_ari" %in% names(df)) && any(is.finite(suppressWarnings(as.numeric(df$stream_ab_ari))))
  if (!isTRUE(force) && has_sa_p && has_ari) return(df)

  cands <- .collect_post_join_bio_partitions_s07(df, min_n = min_n)
  if (length(cands) == 0L) return(df)

  lat_v <- if ("decimalLatitude" %in% names(df)) suppressWarnings(as.numeric(df$decimalLatitude)) else if ("latitude" %in% names(df)) suppressWarnings(as.numeric(df$latitude)) else rep(NA_real_, n)
  lon_v <- if ("decimalLongitude" %in% names(df)) suppressWarnings(as.numeric(df$decimalLongitude)) else if ("longitude" %in% names(df)) suppressWarnings(as.numeric(df$longitude)) else rep(NA_real_, n)
  sb_v <- if ("stream_b_ecotype_regime" %in% names(df)) .s07_sa_nz(df$stream_b_ecotype_regime) else rep("", n)
  if (!any(grepl("^Ecotype_", sb_v)) && ("ecotype_regime" %in% names(df))) {
    er_v <- .s07_sa_nz(df$ecotype_regime)
    if (any(grepl("^Ecotype_", er_v))) sb_v <- er_v
  }
  sb_clean <- ifelse(grepl("^Ecotype_", sb_v), sb_v, NA_character_)

  ed_pool <- intersect(c(
    "lithic_outcrop_index", "outcrop_ler_10km", "fine_soil_ph", "fine_soil_sand",
    "fine_soil_clay", "fine_bedrock_depth_cm", "dtb_abs_cm_250m", "soil_ca_mg_molar_ratio",
    "wetland_seepage_index", "topo_tpi_1000m", "elevation_m", "bio1_temp_mean", "bio12_precip_annual"
  ), names(df))
  X_env <- NULL
  if (length(ed_pool) >= 2L) {
    xm <- as.matrix(sapply(ed_pool, function(cl) suppressWarnings(as.numeric(df[[cl]]))))
    if (is.null(dim(xm))) xm <- matrix(xm, nrow = n, dimnames = list(NULL, ed_pool))
    ok_cols <- apply(xm, 2L, function(v) sum(is.finite(v)) >= 8L && isTRUE(stats::sd(v[is.finite(v)]) > 1e-8))
    if (sum(ok_cols) >= 2L) {
      X_env <- xm[, ok_cols, drop = FALSE]
      for (j in seq_len(ncol(X_env))) {
        mj <- stats::median(X_env[is.finite(X_env[, j]), j])
        X_env[!is.finite(X_env[, j]), j] <- if (is.finite(mj)) mj else 0.0
      }
    }
  }

  eval_one <- function(idx) {
    cand <- cands[[idx]]
    lbl <- cand$labels
    ari_v <- .compute_hubert_arabie_ari_s07(lbl, sb_clean)
    np_p <- NA_real_
    ok_geo <- !is.na(lbl) & is.finite(lat_v) & is.finite(lon_v)
    if (!is.null(X_env) && sum(ok_geo) >= 10L && length(unique(lbl[ok_geo])) >= 2L && exists("run_nunes_pearson_biogeographic_null", mode = "function")) {
      np_r <- tryCatch(
        run_nunes_pearson_biogeographic_null(
          X_env[ok_geo, , drop = FALSE],
          cbind(lon_v[ok_geo], lat_v[ok_geo]),
          lbl[ok_geo],
          pred_cols = colnames(X_env),
          mode = "confirmatory",
          B = as.integer(B),
          seed = as.integer(seed) + as.integer(idx)
        ),
        error = function(e) NULL
      )
      if (is.list(np_r) && is.finite(np_r$p_nunes)) np_p <- round(as.numeric(np_r$p_nunes), 4)
    }
    list(idx = idx, source = cand$source, labels = lbl, ari = ari_v, nunes_p = np_p)
  }

  n_c <- length(cands)
  can_par <- (n_c > 1L) && exists("plantmatics_par_lapply", mode = "function") && exists("resolve_plantmatics_workers", mode = "function") && (resolve_plantmatics_workers(n_c, n_c) >= 2L)
  if (can_par) {
    gc(FALSE)
    res_list <- plantmatics_par_lapply(seq_len(n_c), eval_one, mc.cores = resolve_plantmatics_workers(n_c, n_c))
  } else {
    res_list <- lapply(seq_len(n_c), eval_one)
  }

  # Deterministic priority selection: first partition with finite Nunes p or ARI, else highest priority candidate
  chosen <- res_list[[1L]]
  for (rr in res_list) {
    if (is.list(rr) && (is.finite(rr$nunes_p) || is.finite(rr$ari))) { chosen <- rr; break }
  }
  if (!("stream_a_bio_lineage" %in% names(df)) || isTRUE(force) || all(!nzchar(.s07_sa_nz(df$stream_a_bio_lineage)))) {
    df$stream_a_bio_lineage <- ifelse(is.na(chosen$labels), "", as.character(chosen$labels))
  }
  if (!("stream_a_partition_source" %in% names(df)) || isTRUE(force) || all(!nzchar(.s07_sa_nz(df$stream_a_partition_source)))) {
    df$stream_a_partition_source <- rep(as.character(chosen$source), n)
  }
  if (!has_sa_p || isTRUE(force)) df$stream_a_nunes_p <- rep(chosen$nunes_p, n)
  if (!has_ari || isTRUE(force)) df$stream_ab_ari <- rep(chosen$ari, n)
  df
}
