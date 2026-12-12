if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/synthesis/triage/step07_spatial_outlier_utils.R
# Species-adaptive spatial outlier detection (Zizka et al. 2019 5*IQR / 5*MAD;
# Chapman 2005 / Robertson et al. 2016 Reverse Jackknife) and four-block
# multi-modal consensus adjudication (Serra-Diaz et al. 2024).
# Zero Tier_1_Gold exemption: only verified nomenclatural types (type_rank >= 1)
# are exempt from active-anchor quarantine while still emitting anomaly audits.
# ==============================================================================

.so_haversine_km_mat <- function(lat_v, lon_v) {
  n <- length(lat_v)
  if (n <= 1L) return(matrix(0.0, nrow = n, ncol = n))
  if (exists("packera_haversine_km", mode = "function")) {
    dm <- packera_haversine_km(lat_v, lon_v, pairwise = TRUE, earth_radius_km = 6371.0088)
    diag(dm) <- 0.0
    return(dm)
  }
  r <- pi / 180.0
  la <- lat_v * r
  lo <- lon_v * r
  dlat <- outer(la, la, "-")
  dlon <- outer(lo, lo, "-")
  a <- sin(dlat * 0.5)^2 + outer(cos(la), cos(la), "*") * sin(dlon * 0.5)^2
  dm <- 2.0 * 6371.0088 * asin(pmin(1.0, sqrt(pmax(0.0, a))))
  dim(dm) <- c(n, n)
  diag(dm) <- 0.0
  dm
}

.so_to_bool <- function(x, n) {
  if (n <= 0L) return(logical(0))
  if (exists("coerce_bool_vec_r", mode = "function")) return(coerce_bool_vec_r(x, n = n))
  if (is.null(x) || length(x) == 0L) return(rep(FALSE, n))
  if (length(x) != n) x <- rep_len(x, n)
  if (is.logical(x)) return(!is.na(x) & x)
  if (is.numeric(x) || is.integer(x)) return(!is.na(x) & is.finite(x) & x != 0)
  sx <- tolower(trimws(as.character(x)))
  !is.na(sx) & (sx %in% c("true", "1", "t", "yes"))
}

.so_pick_num <- function(df, cols, n) {
  out <- rep(NA_real_, n)
  if (is.null(df) || !is.data.frame(df) || n == 0L) return(out)
  for (cn in intersect(cols, names(df))) {
    v <- suppressWarnings(as.numeric(df[[cn]]))
    m <- !is.finite(out) & is.finite(v)
    if (any(m)) out[m] <- v[m]
  }
  out
}

.so_pick_chr <- function(df, cols, n, default = "") {
  out <- rep("", n)
  if (is.null(df) || !is.data.frame(df) || n == 0L) return(rep(default, n))
  for (cn in intersect(cols, names(df))) {
    v <- trimws(as.character(df[[cn]]))
    v[is.na(v) | toupper(v) %in% c("", "NA", "NAN", "NONE", "NULL")] <- ""
    m <- !nzchar(out) & nzchar(v)
    if (any(m)) out[m] <- v[m]
  }
  if (nzchar(default)) out[!nzchar(out)] <- default
  out
}

.so_resolve_types <- function(df, is_type_vec = NULL) {
  n <- if (is.data.frame(df)) nrow(df) else 0L
  if (n == 0L) return(logical(0))
  if (!is.null(is_type_vec) && length(is_type_vec) == n) return(.so_to_bool(is_type_vec, n))
  if (exists(".identify_type_specimen_vec", mode = "function")) {
    ti <- tryCatch(.identify_type_specimen_vec(df), error = function(e) NULL)
    if (!is.null(ti$type_rank) && length(ti$type_rank) == n) {
      return(!is.na(ti$type_rank) & as.integer(ti$type_rank) >= 1L)
    }
  }
  if ("is_type_specimen" %in% names(df)) return(.so_to_bool(df$is_type_specimen, n))
  rep(FALSE, n)
}

.reverse_jackknife_upper <- function(x, min_n = 5L, min_gap_km = 50.0) {
  n <- length(x)
  out <- rep(FALSE, n)
  fin <- which(is.finite(x))
  nf <- length(fin)
  if (nf < as.integer(min_n)) return(out)
  ord <- fin[order(x[fin])]
  v <- x[ord]
  if (stats::sd(v) <= 1e-6) return(out)
  gaps <- diff(v)
  mg <- mean(gaps)
  sg <- stats::sd(gaps)
  if (!is.finite(sg)) sg <- 0.0
  t_crit <- 0.95 * sqrt(as.numeric(nf)) + 0.2
  thr <- mg + t_crit * max(sg, 1e-6)
  start_k <- max(1L, as.integer(floor(0.5 * nf)))
  hits <- which(seq_along(gaps) >= start_k & gaps > thr & gaps >= min_gap_km)
  if (length(hits) == 0L) return(out)
  cut_k <- hits[1L]
  out[ord[(cut_k + 1L):nf]] <- TRUE
  out
}

detect_species_adaptive_spatial_outliers <- function(
  df,
  taxon_col = "species_standardized",
  iqr_mult = 5.0,
  mad_mult = 5.0,
  min_n_taxon = 5L,
  min_mean_km = 150.0,
  min_nn_km = 100.0,
  local_radius_km = 50.0,
  min_documented_cluster_gatherings = 3L,
  is_type_vec = NULL
) {
  n <- if (is.data.frame(df)) nrow(df) else 0L
  if (n == 0L) {
    return(list(
      spatial_outlier_flag = logical(0),
      spatial_outlier_anchor_quarantine = logical(0),
      type_spatial_anomaly_check = logical(0),
      spatial_outlier_method = character(0),
      spatial_outlier_nn_km = numeric(0),
      spatial_outlier_mean_km = numeric(0),
      local_gatherings_50km = integer(0)
    ))
  }
  lat_v <- .so_pick_num(df, c("decimalLatitude", "latitude"), n)
  lon_v <- .so_pick_num(df, c("decimalLongitude", "longitude"), n)
  has_ll <- is.finite(lat_v) & is.finite(lon_v) & abs(lat_v) <= 90.0 & abs(lon_v) <= 180.0 & !(abs(lat_v) < 1e-4 & abs(lon_v) < 1e-4)
  is_cent <- if ("is_centroid_or_inst_coord" %in% names(df)) .so_to_bool(df$is_centroid_or_inst_coord, n) else rep(FALSE, n)
  is_type <- .so_resolve_types(df, is_type_vec = is_type_vec)
  tx_v <- .so_pick_chr(df, c(taxon_col, "species_standardized", "scientificName"), n, default = "")
  usda_v <- tolower(.so_pick_chr(df, c("usda_county_status"), n, default = ""))
  is_usda_out <- usda_v %in% c("out_of_range", "natureserve_exotic_or_waif")
  exs_v <- .so_pick_chr(df, c("exsiccatae_key", "catalogNumber"), n, default = "")
  exs_v[!nzchar(exs_v)] <- paste0("ROW_", which(!nzchar(exs_v)))

  sp_flag <- rep(FALSE, n)
  sp_method <- rep("", n)
  nn_km_out <- rep(NA_real_, n)
  mean_km_out <- rep(NA_real_, n)
  loc_gath_out <- rep(NA_integer_, n)

  valid_taxa <- unique(tx_v[nzchar(tx_v) & !(tx_v %in% c("Unknown", "Unassigned_Packera", "Packera sp. nov."))])
  if (length(valid_taxa) > 1L) {
    tx_n <- vapply(valid_taxa, function(tx) sum(tx_v == tx & has_ll & !is_cent), integer(1L))
    valid_taxa <- valid_taxa[order(-tx_n, valid_taxa)]
  }
  eval_tx_so <- function(tx) {
    idx_tx <- which(tx_v == tx & has_ll & !is_cent); nt <- length(idx_tx)
    if (nt < as.integer(min_n_taxon)) return(NULL)
    g_key <- paste0(exs_v[idx_tx], "|", round(lat_v[idx_tx], 4), "|", round(lon_v[idx_tx], 4))
    ug <- which(!duplicated(g_key)); map_u <- match(g_key, g_key[ug]); nu <- length(ug)
    if (nu < 3L) return(NULL)
    D_u <- .so_haversine_km_mat(lat_v[idx_tx[ug]], lon_v[idx_tx[ug]]); diag(D_u) <- NA_real_
    mean_u <- rowMeans(D_u, na.rm = TRUE)
    nn_u <- apply(D_u, 1L, function(r) { f <- r[is.finite(r)]; if (length(f) > 0L) min(f) else NA_real_ })
    mean_d <- mean_u[map_u]; nn_d <- nn_u[map_u]

    q_m <- stats::quantile(mean_u, probs = c(0.25, 0.50, 0.75), na.rm = TRUE, names = FALSE)
    iqr_m <- q_m[3L] - q_m[1L]; mad_m <- 1.4826 * stats::mad(mean_u, constant = 1.0, na.rm = TRUE)
    eff_min_mean <- max(15.0, min(as.numeric(min_mean_km), q_m[3L] + 8.0 * max(iqr_m, mad_m, 2.0)))
    eff_min_nn <- max(15.0, min(as.numeric(min_nn_km), 6.0 * max(iqr_m, mad_m, 2.5)))
    eff_gap <- max(15.0, min(50.0, 4.0 * max(iqr_m, mad_m, 3.0))); eff_min_u <- min(as.integer(min_n_taxon), nu)
    flag_iqr <- is.finite(mean_d) & is.finite(iqr_m) & (iqr_m > 1e-6) & (mean_d > q_m[3L] + iqr_mult * iqr_m)
    flag_mad <- is.finite(mean_d) & is.finite(mad_m) & (mad_m > 1e-6) & (mean_d > q_m[2L] + mad_mult * mad_m)
    flag_rj_mean <- .reverse_jackknife_upper(mean_u, min_n = eff_min_u, min_gap_km = eff_gap)[map_u]
    flag_rj_nn <- .reverse_jackknife_upper(nn_u, min_n = eff_min_u, min_gap_km = eff_gap)[map_u] & is.finite(nn_d) & (nn_d >= eff_min_nn)

    loc_u <- vapply(seq_len(nu), function(j) length(unique(exs_v[idx_tx[ug[which(is.na(D_u[j, ]) | D_u[j, ] <= local_radius_km)]]])), integer(1))
    loc_g <- loc_u[map_u]
    raw_hit <- (flag_iqr | flag_mad | flag_rj_mean | flag_rj_nn) & is.finite(mean_d) & (mean_d >= eff_min_mean)
    doc_disj_exempt <- (!is_usda_out[idx_tx]) & (loc_g >= as.integer(min_documented_cluster_gatherings)) & is.finite(nn_d) & (nn_d < eff_min_nn)
    eff_hit <- raw_hit & !doc_disj_exempt
    if (sum(eff_hit[ug]) > max(1L, as.integer(floor(0.25 * nu)))) {
      eff_hit <- eff_hit & (is_usda_out[idx_tx] | (is.finite(nn_d) & nn_d >= eff_min_nn & loc_g < as.integer(min_documented_cluster_gatherings)))
    }
    hit_j <- which(eff_hit); hit_m <- vapply(hit_j, function(j) {
      ms <- c(if (flag_iqr[j]) "Zizka_5xIQR", if (flag_mad[j]) "Zizka_5xMAD", if (flag_rj_mean[j]) "ReverseJackknife_MeanDist", if (flag_rj_nn[j]) "ReverseJackknife_NN")
      paste(ms, collapse = "+")
    }, character(1L))
    list(idx_tx = idx_tx, mean_km = round(mean_d, 2), nn_km = round(nn_d, 2), loc_g = loc_g, hit_idx = idx_tx[hit_j], hit_m = hit_m)
  }
  nw_so <- if (length(valid_taxa) >= 2L && n >= 200L && exists("plantmatics_par_lapply", mode = "function") && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(64L, length(valid_taxa)) else 1L
  so_res <- if (nw_so > 1L) plantmatics_par_lapply(valid_taxa, eval_tx_so, mc.cores = nw_so, mc.preschedule = FALSE) else lapply(valid_taxa, eval_tx_so)
  for (sr in so_res) {
    if (is.null(sr)) next
    mean_km_out[sr$idx_tx] <- sr$mean_km; nn_km_out[sr$idx_tx] <- sr$nn_km; loc_gath_out[sr$idx_tx] <- sr$loc_g
    if (length(sr$hit_idx) > 0L) { sp_flag[sr$hit_idx] <- TRUE; sp_method[sr$hit_idx] <- sr$hit_m }
  }

  # Zero Tier_1_Gold exemption: ONLY verified nomenclatural types (type_rank >= 1) are immune from anchor quarantine
  anchor_q <- sp_flag & !is_type
  type_chk <- sp_flag & is_type
  list(
    spatial_outlier_flag = sp_flag,
    spatial_outlier_anchor_quarantine = anchor_q,
    type_spatial_anomaly_check = type_chk,
    spatial_outlier_method = sp_method,
    spatial_outlier_nn_km = nn_km_out,
    spatial_outlier_mean_km = mean_km_out,
    local_gatherings_50km = loc_gath_out
  )
}

adjudicate_spatial_outlier_consensus <- function(df, sp_out_res = NULL, is_intra = FALSE) {
  n <- if (is.data.frame(df)) nrow(df) else 0L
  if (n == 0L) {
    return(data.frame(
      spatial_outlier_flag = logical(0), spatial_outlier_method = character(0),
      spatial_outlier_nn_km = numeric(0), spatial_outlier_mean_km = numeric(0),
      spatial_outlier_verdict = character(0), spatial_outlier_alt_taxon = character(0),
      spatial_outlier_blocks_confirm = integer(0), spatial_outlier_blocks_contradict = integer(0),
      spatial_outlier_rationale = character(0), stringsAsFactors = FALSE
    ))
  }
  if (is.null(sp_out_res)) sp_out_res <- detect_species_adaptive_spatial_outliers(df)
  is_t <- .so_resolve_types(df)
  sp_v <- .so_pick_chr(df, c("species_standardized", "scientificName"), n, default = "Unknown")
  morph_sp <- .so_pick_chr(df, c("cda_predicted_taxon"), n, default = "")
  cda_p <- .so_pick_num(df, c("cda_oof_posterior_prob", "cda_posterior_prob"), n)
  self_d2 <- .so_pick_num(df, c("self_morph_mahal_d2", "type_morph_mahal_d2"), n)
  self_df <- .so_pick_num(df, c("self_morph_df"), n)
  self_df[!is.finite(self_df) | self_df < 1.0] <- 5.0
  typ_m <- if ("is_typical_morphotype" %in% names(df)) .so_to_bool(df$is_typical_morphotype, n) else rep(FALSE, n)
  min_cong_tx <- .so_pick_chr(df, c("min_congener_taxon"), n, default = "")
  min_cong_d2 <- .so_pick_num(df, c("min_congener_mahal_d2"), n)
  osr_df <- .so_pick_num(df, c("open_set_df", "osr_df"), n); osr_df[!is.finite(osr_df) | osr_df < 1.0] <- 5.0

  edaph_sp <- .so_pick_chr(df, c("edaphic_best_fit_taxon", "rf_predicted_taxon"), n, default = "")
  rf_p <- .so_pick_num(df, c("rf_predicted_prob"), n)
  rf_giv <- .so_pick_num(df, c("rf_given_taxon_prob"), n)
  ed_z <- .so_pick_num(df, c("edaphic_z_score", "type_edaphic_z_score"), n)
  cl_z <- .so_pick_num(df, c("climatic_z_score"), n)

  is_anth <- if ("is_active_anthesis" %in% names(df)) .so_to_bool(df$is_active_anthesis, n) else rep(FALSE, n)
  ddoy <- abs(.so_pick_num(df, c("delta_doy_resid", "delta_doy"), n))

  g_pred <- .so_pick_chr(df, c("geno_predicted_taxon"), n, default = "")
  g_prob <- .so_pick_num(df, c("geno_posterior_prob"), n)
  g_qc <- if ("geno_quality_pass" %in% names(df)) .so_to_bool(df$geno_quality_pass, n) else rep(FALSE, n)
  g_adm <- if ("is_geno_admixed" %in% names(df)) .so_to_bool(df$is_geno_admixed, n) else rep(FALSE, n)
  g_tier <- .so_pick_chr(df, c("geno_linkage_tier", "linkage_tier"), n, default = "")
  g_direct <- if (any(c("geno_linkage_tier", "linkage_tier") %in% names(df))) (g_tier %in% c("G1_Direct_Voucher", "G1_Exsiccatae_Isoduplicate", "G2_Population_Voucher_Proxy")) else rep(TRUE, n)

  verdict <- rep("None", n)
  alt_tx <- rep(NA_character_, n)
  n_conf_v <- integer(n)
  n_cont_v <- integer(n)
  rat_v <- rep("", n)

  for (i in which(sp_out_res$spatial_outlier_flag)) {
    gsp <- sp_v[i]
    if (is_t[i]) {
      verdict[i] <- "Type_Spatial_Anomaly_Check"
      rat_v[i] <- sprintf(
        " [Type_Spatial_Anomaly_Check: %s (nn=%.0f km, mean=%.0f km); verified type immune from anchor quarantine]",
        sp_out_res$spatial_outlier_method[i], sp_out_res$spatial_outlier_nn_km[i], sp_out_res$spatial_outlier_mean_km[i]
      )
      next
    }
    # Block 1: Morphology
    b1 <- "neutral"
    b1_alt <- NA_character_
    if ((nzchar(morph_sp[i]) && morph_sp[i] == gsp && is.finite(cda_p[i]) && cda_p[i] >= 0.70) ||
        typ_m[i] || (is.finite(self_d2[i]) && self_d2[i] <= stats::qchisq(0.95, df = self_df[i]))) {
      b1 <- "confirm"
    } else if (nzchar(morph_sp[i]) && morph_sp[i] != gsp && is.finite(cda_p[i]) && cda_p[i] >= 0.70) {
      b1 <- "contradict"; b1_alt <- morph_sp[i]
    } else if (is.finite(self_d2[i]) && self_d2[i] > stats::qchisq(0.95, df = self_df[i]) &&
               nzchar(min_cong_tx[i]) && min_cong_tx[i] != gsp &&
               is.finite(min_cong_d2[i]) && min_cong_d2[i] <= stats::qchisq(0.90, df = osr_df[i])) {
      b1 <- "contradict"; b1_alt <- min_cong_tx[i]
    }

    # Block 2: Ecology / Climate
    b2 <- "neutral"
    b2_alt <- NA_character_
    if ((is.finite(rf_giv[i]) && rf_giv[i] >= 0.35) ||
        (nzchar(edaph_sp[i]) && edaph_sp[i] == gsp && (!is.finite(ed_z[i]) || ed_z[i] <= 2.5)) ||
        (is.finite(ed_z[i]) && ed_z[i] <= 2.0 && (!is.finite(cl_z[i]) || cl_z[i] <= 3.0))) {
      b2 <- "confirm"
    } else if ((is.finite(cl_z[i]) && cl_z[i] > 3.5 && (!is.finite(rf_giv[i]) || rf_giv[i] < 0.25)) ||
               (nzchar(edaph_sp[i]) && edaph_sp[i] != gsp && is.finite(rf_p[i]) && rf_p[i] >= 0.60)) {
      b2 <- "contradict"
      if (nzchar(edaph_sp[i]) && edaph_sp[i] != gsp) b2_alt <- edaph_sp[i]
    }

    # Block 3: Phenology
    b3 <- "neutral"
    if (is_anth[i] && is.finite(ddoy[i])) {
      if (ddoy[i] <= 25.0) b3 <- "confirm" else if (ddoy[i] >= 40.0) b3 <- "contradict"
    }

    # Block 4: Genomics
    b4 <- "neutral"
    b4_alt <- NA_character_
    if (g_direct[i] && g_qc[i] && !g_adm[i] && nzchar(g_pred[i]) && is.finite(g_prob[i]) && g_prob[i] >= 0.85) {
      if (g_pred[i] == gsp) b4 <- "confirm" else { b4 <- "contradict"; b4_alt <- g_pred[i] }
    }

    blks <- c(morph = b1, eco = b2, pheno = b3, geno = b4)
    n_conf <- sum(blks == "confirm")
    n_cont <- sum(blks == "contradict")
    n_conf_v[i] <- as.integer(n_conf)
    n_cont_v[i] <- as.integer(n_cont)

    cand_alt <- if (!is.na(b4_alt)) b4_alt else if (!is.na(b1_alt)) b1_alt else b2_alt
    if (!is_intra && b4 != "confirm" && (b4 == "contradict" || (n_cont >= 2L && n_conf == 0L) || (b1 == "contradict" && b2 == "contradict")) && !is.na(cand_alt) && nzchar(cand_alt) && cand_alt != gsp) {
      verdict[i] <- "Misidentification_Reassign"
      alt_tx[i] <- cand_alt
      rat_v[i] <- sprintf(
        " [Spatial Outlier Consensus (Serra-Diaz 2024): %s (nn=%.0f km, mean=%.0f km); %d/4 blocks contradict %s -> %s]",
        sp_out_res$spatial_outlier_method[i], sp_out_res$spatial_outlier_nn_km[i], sp_out_res$spatial_outlier_mean_km[i], n_cont, gsp, cand_alt
      )
    } else if (b4 == "confirm" || (b1 == "confirm" && (b2 == "confirm" || b3 == "confirm"))) {
      verdict[i] <- "Verified_Disjunct_Range_Extension"
      rat_v[i] <- sprintf(
        " [Verified Disjunct Range Extension: %s (nn=%.0f km, mean=%.0f km); %d/4 blocks confirm %s]",
        sp_out_res$spatial_outlier_method[i], sp_out_res$spatial_outlier_nn_km[i], sp_out_res$spatial_outlier_mean_km[i], n_conf, gsp
      )
    } else {
      verdict[i] <- "Spatial_Outlier_Review"
      if (!is.na(cand_alt) && nzchar(cand_alt) && cand_alt != gsp) alt_tx[i] <- cand_alt
      rat_v[i] <- sprintf(
        " [Spatial Outlier Review: %s (nn=%.0f km, mean=%.0f km); confirm=%d, contradict=%d blocks; verify locality and ID]",
        sp_out_res$spatial_outlier_method[i], sp_out_res$spatial_outlier_nn_km[i], sp_out_res$spatial_outlier_mean_km[i], n_conf, n_cont
      )
    }
  }

  data.frame(
    spatial_outlier_flag = as.logical(sp_out_res$spatial_outlier_flag),
    spatial_outlier_method = as.character(sp_out_res$spatial_outlier_method),
    spatial_outlier_nn_km = as.numeric(sp_out_res$spatial_outlier_nn_km),
    spatial_outlier_mean_km = as.numeric(sp_out_res$spatial_outlier_mean_km),
    spatial_outlier_verdict = as.character(verdict),
    spatial_outlier_alt_taxon = as.character(alt_tx),
    spatial_outlier_blocks_confirm = as.integer(n_conf_v),
    spatial_outlier_blocks_contradict = as.integer(n_cont_v),
    spatial_outlier_rationale = as.character(rat_v),
    stringsAsFactors = FALSE
  )
}
