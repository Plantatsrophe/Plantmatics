if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/synthesis/discovery/step07_followup_voucher_recruitment.R
# Unified Post-Delimitation Follow-Up Voucher Recruitment Engine (Phase C3 & Stage 6B).
# Screens 100% of parent sheets (georeferenced + ungeoreferenced), empirical complex
# peers, and non-taphonomic Phase A/B1 quarantines for newly delimited novel taxa,
# resurrected/elevated Stage 6B names, and untypified Stage 6A segregates.
# Pure POSIX ERE compliant (zero Perl escapes); bit-exact 1-vs-N parallel parity.
# ==============================================================================

if (!exists("compute_scale_free_spatial_eco_gate_r", mode = "function") && file.exists("plantmatics/synthesis/discovery/step07_scale_free_spatial_gate.R")) {
  source("plantmatics/synthesis/discovery/step07_scale_free_spatial_gate.R")
}
if (!exists("plantmatics_par_lapply", mode = "function") && file.exists("plantmatics/core/r_bridge/db_r_env_parallel.R")) {
  source("plantmatics/core/r_bridge/db_r_env_parallel.R")
}

.REC_MORPHO_BLOCKS <- list(
  Basal_Outline_Topology = c(
    "PC1", "PC2", "PC3", "PC4", "PC5", "PC6", "ECT_PC1", "ECT_PC2", "ECT_PC3", "ECT_PC4",
    "aspect_ratio", "basal_cordate_index", "solidity", "margin_serration_index",
    "petiole_to_blade_ratio", "log_centsize_mm", "sinus_indentation_ratio", "lateral_lobe_count",
    "circularity", "blade_length_mm", "blade_width_mm"
  ),
  Vestiture_Photometry = c(
    "blade_cie_l_q85_sheet_delta", "vest_white_wool_frac", "vest_wool_whiteness_idx",
    "cauline_cie_l_q85_sheet_delta", "basal_to_cauline_wool_delta", "vest_gabor_fine"
  ),
  Vegetative_Habit = c("stolon_bridge_score", "root_spread_ar", "plant_height_cm", "petiole_length_mm", "plant_height_mm"),
  Capitulum_Corymb = c("log1p_capitulum_count", "corymb_flatness_ratio", "involucre_height_mm", "phyllary_tip_melanism_l", "corymb_span_mm"),
  Cauline_Ontogeny = c("dissection_index", "auriculate_clasping_score", "heteroblasty_ect_distance", "ontogeny_solidity_slope", "ontogeny_ar_slope")
)

.rec_select_features <- function(df, idx_tr) {
  base_c <- unique(unlist(.REC_MORPHO_BLOCKS, use.names = FALSE))
  micro_c <- grep("^micro_", names(df), value = TRUE)
  all_c <- intersect(unique(c(base_c, micro_c)), names(df))
  if ("plant_height_cm" %in% all_c && "plant_height_mm" %in% all_c) all_c <- setdiff(all_c, "plant_height_mm")
  is_cal <- .rec_bool(df, "is_calibrated_mm", nrow(df))[idx_tr]
  mm_c <- grep("_(mm|cm)$", all_c, value = TRUE)
  cov_v <- numeric(0); denom <- max(1L, length(idx_tr))
  for (cl in all_c) {
    v <- suppressWarnings(as.numeric(df[[cl]][idx_tr]))
    if (cl %in% mm_c) v[!is_cal] <- NA_real_
    f <- v[is.finite(v)]
    if (length(f) >= max(4L, ceiling(0.25 * denom)) && isTRUE(stats::sd(f) > 1e-6)) cov_v[cl] <- length(f) / denom
  }
  max_p <- max(2L, min(18L, floor(length(idx_tr) / 2L)))
  if (length(cov_v) <= max_p) return(names(cov_v))
  names(sort(cov_v, decreasing = TRUE))[seq_len(max_p)]
}

.rec_build_X <- function(df, cols) {
  is_cal <- .rec_bool(df, "is_calibrated_mm", nrow(df))
  mm_c <- grep("_(mm|cm)$", cols, value = TRUE)
  X <- matrix(NA_real_, nrow = nrow(df), ncol = length(cols), dimnames = list(NULL, cols))
  for (j in seq_along(cols)) {
    v <- suppressWarnings(as.numeric(df[[cols[j]]]))
    if (cols[j] %in% mm_c) v[!is_cal] <- NA_real_
    X[, j] <- v
  }
  X
}

.rec_fit_shrinkage_cda <- function(X_tr, y_tr, X_pool_ref = NULL) {
  p <- ncol(X_tr); Z <- X_tr
  meds <- numeric(p); sds <- numeric(p)
  for (j in seq_len(p)) {
    vj <- Z[, j]; ok <- is.finite(vj)
    meds[j] <- if (any(ok)) stats::median(vj[ok]) else 0.0
    sj <- if (sum(ok) >= 2L) stats::sd(vj[ok]) else 1.0
    sds[j] <- if (is.finite(sj) && sj > 1e-6) sj else 1.0
    Z[!ok, j] <- meds[j]; Z[, j] <- (Z[, j] - meds[j]) / sds[j]
  }
  i0 <- which(y_tr == 0L); i1 <- which(y_tr == 1L)
  n0 <- length(i0); n1 <- length(i1)
  Z0 <- Z[i0, , drop = FALSE]; Z1 <- Z[i1, , drop = FALSE]
  m1 <- colMeans(Z1)
  # Robust 50%-breakdown PU purification of parent class 0 against misfiled segregate contamination
  m0_med <- apply(Z0, 2L, stats::median)
  sc0 <- pmax(apply(Z0, 2L, function(v) 1.4826 * stats::mad(v, constant = 1.0)), 0.15)
  d0_rob <- rowMeans((sweep(Z0, 2L, m0_med, "-") / rep(sc0, each = n0))^2)
  d1_rob <- rowMeans((sweep(Z0, 2L, m1, "-") / rep(sc0, each = n0))^2)
  w0 <- ifelse(d1_rob < d0_rob, 0.02, 1.0 / (1.0 + pmax(0.0, d0_rob - 2.0) / 4.0))
  if (sum(w0) <= 1e-6) w0 <- rep(1.0, n0)
  w0 <- w0 / sum(w0)
  m0 <- as.numeric(crossprod(w0, Z0))
  Z0c <- sweep(Z0, 2L, m0, "-")
  S0 <- if (n0 >= 2L) crossprod(Z0c * sqrt(w0)) / max(0.25, 1.0 - sum(w0^2)) else diag(1.0, p)
  S1 <- if (n1 >= 2L) stats::cov(Z1) else S0
  if (n1 < 8L && !is.null(X_pool_ref) && nrow(X_pool_ref) >= 10L) {
    Zp <- X_pool_ref
    for (j in seq_len(p)) { bad <- !is.finite(Zp[, j]); if (any(bad)) Zp[bad, j] <- meds[j]; Zp[, j] <- (Zp[, j] - meds[j]) / sds[j] }
    S_ref <- stats::cov(Zp)
    w_a <- max(0.0, min(0.7, (n1 - 1.0) / 8.0))
    Sp <- (1.0 - w_a) * (0.80 * S0 + 0.20 * S_ref) + w_a * S1
  } else {
    Sp <- 0.5 * (S0 + S1)
  }
  Sp[!is.finite(Sp)] <- 0.0
  lam <- min(0.65, max(0.12, as.numeric(p) / max(4.0, as.numeric(n0 + n1 - 2L))))
  d_sp <- diag(Sp); d_sp[!is.finite(d_sp) | d_sp < 1e-5] <- 1.0
  Sigma <- (1.0 - lam) * Sp + lam * diag(d_sp, nrow = p)
  Sigma_inv <- tryCatch(solve(Sigma), error = function(e) MASS::ginv(Sigma))
  scale_n1 <- if (n1 < 8L) (1.0 + 1.0 / max(1.0, as.numeric(n1))) else 1.0
  list(meds = meds, sds = sds, m0 = m0, m1 = m1, Sigma_inv = Sigma_inv, scale_n1 = scale_n1, p = p, n1 = n1)
}

.rec_pred_shrinkage_cda <- function(mdl, X_te) {
  p <- mdl$p; Z <- X_te
  for (j in seq_len(p)) {
    bad <- !is.finite(Z[, j]); if (any(bad)) Z[bad, j] <- mdl$meds[j]
    Z[, j] <- (Z[, j] - mdl$meds[j]) / mdl$sds[j]
  }
  d0 <- sweep(Z, 2L, mdl$m0, "-"); d1 <- sweep(Z, 2L, mdl$m1, "-")
  d2_0 <- pmax(0.0, rowSums((d0 %*% mdl$Sigma_inv) * d0))
  d2_1 <- pmax(0.0, rowSums((d1 %*% mdl$Sigma_inv) * d1)) / mdl$scale_n1
  logit_v <- pmax(-25.0, pmin(25.0, 0.5 * (d2_0 - d2_1)))
  prob1 <- 1.0 / (1.0 + exp(-logit_v))
  bf10 <- pmin(9999.0, prob1 / pmax(1e-6, 1.0 - prob1))
  list(prob = prob1, bf = bf10, score = logit_v, d2_parent = d2_0, d2_target = d2_1)
}

.rec_deme_blocks <- function(df, idx) {
  lat <- .rec_num(df, c("decimalLatitude", "latitude"), nrow(df))[idx]
  lon <- .rec_num(df, c("decimalLongitude", "longitude"), nrow(df))[idx]
  exs <- .rec_chr(df, c("exsiccatae_key", "catalogNumber"), nrow(df))[idx]
  ok <- is.finite(lat) & is.finite(lon)
  blk <- paste0("EXS_", exs)
  if (any(ok)) blk[ok] <- sprintf("G_%d_%d", round(lat[ok] / 0.14), round(lon[ok] / 0.14))
  blk
}

.rec_is_protected_type <- function(df) {
  n <- nrow(df)
  is_t <- .rec_bool(df, "is_type_specimen", n)
  ts <- tolower(.rec_chr(df, c("type_status"), n))
  is_t <- is_t | grepl("holotype|isotype|lectotype|neotype|syntype|epitype|type", ts)
  tier <- .rec_chr(df, c("determiner_tier"), n)
  is_t <- is_t | (tier == "Tier_0_Type")
  st <- .rec_chr(df, c("concept_synonymy_status"), n)
  is_t & !(st %in% c("Putative_Novel_Query", "Novel_Query"))
}

score_stage6b_postverdict_determinations_r <- function(
  df, pu_part, idx_tr, y_tr, oof_d2, pr_all, oof_prob,
  focal_taxon, target_name, verdict, concept_row, n_feats = 4L
) {
  n <- nrow(df)
  cat_v <- .rec_chr(df, c("catalogNumber"), n)
  pid_v <- if ("plant_individual_id" %in% names(df)) suppressWarnings(as.integer(df$plant_individual_id)) else rep(0L, n)
  pid_v[is.na(pid_v)] <- 0L
  prot_t <- .rec_is_protected_type(df)
  excl_cats <- unique(c(cat_v[pu_part$idx_cand], pu_part$hom_type_cats, pu_part$post_pub_aut_cats))
  cand_pool <- which(!(cat_v %in% excl_cats) & !prot_t)
  if (length(cand_pool) == 0L) return(data.frame())

  prob_eff <- as.numeric(pr_all$prob_cand); d2_eff <- as.numeric(pr_all$d2_cand)
  if (!is.null(oof_prob) && length(oof_prob) == length(idx_tr)) {
    ok_oof <- is.finite(oof_prob); prob_eff[idx_tr[ok_oof]] <- oof_prob[ok_oof]
  }
  if (!is.null(oof_d2) && length(oof_d2) == length(idx_tr)) {
    ok_d2 <- is.finite(oof_d2); d2_eff[idx_tr[ok_d2]] <- oof_d2[ok_d2]
  }

  q90_d2 <- stats::quantile(oof_d2[y_tr == 1L & is.finite(oof_d2)], probs = 0.90, na.rm = TRUE, names = FALSE)
  if (!is.finite(q90_d2)) q90_d2 <- stats::qchisq(0.90, df = max(2L, as.integer(n_feats)))
  p_c <- prob_eff[cand_pool]; d2_c <- d2_eff[cand_pool]
  sp_gate <- compute_scale_free_spatial_eco_gate_r(
    df, pu_part$idx_cand, cand_pool,
    proto_regs = .rec_parse_set(if ("protologue_ecoregions" %in% names(concept_row)) concept_row$protologue_ecoregions[1L] else ""),
    morph_hit_mask = is.finite(p_c) & (p_c >= 0.75)
  )
  bf_c <- pmin(9999.0, p_c / pmax(1e-6, 1.0 - p_c))
  hit_loc <- which(is.finite(p_c) & p_c >= 0.90 & bf_c >= 10.0 & is.finite(d2_c) & d2_c <= q90_d2 &
                   (!sp_gate$is_spatial_disjunct | sp_gate$corroborated_disjunct))
  if (length(hit_loc) == 0L) return(data.frame())
  hit_i <- cand_pool[hit_loc]

  keep_h <- vapply(seq_along(hit_i), function(hi) {
    sibs <- which(cat_v == cat_v[hit_i[hi]] & pid_v != pid_v[hit_i[hi]])
    !(length(sibs) > 0L && any(is.finite(prob_eff[sibs]) & prob_eff[sibs] < 0.50))
  }, logical(1L))
  hit_i <- hit_i[keep_h]; hit_loc <- hit_loc[keep_h]
  if (length(hit_i) == 0L) return(data.frame())

  data.frame(
    catalogNumber = cat_v[hit_i], plant_individual_id = pid_v[hit_i],
    institutionCode = .rec_chr(df, c("institutionCode"), n)[hit_i],
    parent_species = rep(as.character(focal_taxon), length(hit_i)),
    recommended_infraspecific_taxon = rep(as.character(target_name), length(hit_i)),
    taxonomic_verdict = rep(as.character(verdict), length(hit_i)),
    posterior_prob = round(prob_eff[hit_i], 4), bf_target_vs_given = round(bf_c[hit_loc], 3),
    conformal_mahal_d2 = round(d2_eff[hit_i], 3), conformal_threshold_90 = round(q90_d2, 3),
    spatial_gate_status = sp_gate$spatial_status[hit_loc],
    stateProvince = .rec_chr(df, c("stateProvince"), n)[hit_i],
    county = .rec_chr(df, c("county"), n)[hit_i], stringsAsFactors = FALSE
  )
}

.rec_empty_queue <- function() {
  data.frame(
    concept_id = character(0), source_stage = character(0), target_taxon_label = character(0),
    formal_or_provisional_name = character(0), parent_species = character(0), taxonomic_verdict = character(0),
    is_published_name = logical(0), catalogNumber = character(0), plant_individual_id = integer(0),
    institutionCode = character(0), original_taxon = character(0), determiner_tier = character(0),
    source_pool = character(0), annotation_tier = character(0), review_reason = character(0),
    multiramet_sheet_status = character(0), oof_posterior_prob = numeric(0), bf_target_vs_given = numeric(0),
    conformal_mahal_d2 = numeric(0), conformal_threshold_90 = numeric(0), min_anchor_dist_km = numeric(0),
    adaptive_radius_km = numeric(0), spatial_gate_mode = character(0), spatial_gate_status = character(0),
    local_cluster_gatherings = integer(0), edaphic_z = numeric(0), clim_z = numeric(0),
    enter_verified_eoo = logical(0), decimalLatitude = numeric(0), decimalLongitude = numeric(0),
    is_centroid_or_inst_coord = logical(0), is_sensitive_locality = logical(0),
    stateProvince = character(0), county = character(0), recordedBy = character(0), recordNumber = character(0),
    stringsAsFactors = FALSE
  )
}

run_followup_voucher_recruitment_r <- function(
  master_df, concepts_df, complex_peers_df = NULL, quarantine_df = NULL, seed = 42L
) {
  empty_q <- .rec_empty_queue()
  if (!is.data.frame(master_df) || nrow(master_df) == 0L || !is.data.frame(concepts_df) || nrow(concepts_df) == 0L) {
    return(list(annotation_queue = empty_q, concept_summary = data.frame()))
  }

  df_all <- master_df
  if (!("plant_individual_id" %in% names(df_all))) df_all$plant_individual_id <- 0L
  df_all$._src_quar <- FALSE
  if (is.data.frame(quarantine_df) && nrow(quarantine_df) > 0L && "catalogNumber" %in% names(quarantine_df)) {
    qdf <- quarantine_df
    if (!("plant_individual_id" %in% names(qdf))) qdf$plant_individual_id <- 0L
    sub_col <- .rec_chr(qdf, c("taxonomic_treatment_subtype", "triage_status"), nrow(qdf))
    keep_q <- !(tolower(sub_col) %in% c("taphonomic_artifact", "taphonomic_quarantine")) &
      (sub_col %in% c("Misidentification_Exclude_Ambiguous", "Unsequenced_Intergrade_Quarantine", "Inbound_Reassignment_Rejected", "") |
         grepl("Ambiguous|Intergrade|Rejected|Quarantine", sub_col, ignore.case = TRUE))
    qdf <- qdf[keep_q, , drop = FALSE]
    if (nrow(qdf) > 0L) {
      k_m <- paste(.rec_chr(df_all, "catalogNumber", nrow(df_all)), df_all$plant_individual_id, sep = "||")
      k_q <- paste(.rec_chr(qdf, "catalogNumber", nrow(qdf)), qdf$plant_individual_id, sep = "||")
      qdf <- qdf[!(k_q %in% k_m), , drop = FALSE]
      if (nrow(qdf) > 0L) {
        qdf$._src_quar <- TRUE
        all_cols <- union(names(df_all), names(qdf))
        for (cl in setdiff(all_cols, names(df_all))) df_all[[cl]] <- NA
        for (cl in setdiff(all_cols, names(qdf))) qdf[[cl]] <- NA
        df_all <- rbind(df_all[, all_cols, drop = FALSE], qdf[, all_cols, drop = FALSE])
      }
    }
  }

  n <- nrow(df_all)
  cat_v <- .rec_chr(df_all, c("catalogNumber"), n)
  pid_v <- suppressWarnings(as.integer(df_all$plant_individual_id)); pid_v[is.na(pid_v)] <- 0L
  sp_v <- .rec_chr(df_all, c("species_standardized", "scientificName"), n)
  tier_v <- .rec_chr(df_all, c("determiner_tier"), n)
  sub_m <- .rec_chr(df_all, c("taxonomic_treatment_subtype", "triage_status"), n)
  is_taph <- tolower(sub_m) %in% c("taphonomic_artifact", "taphonomic_quarantine")
  is_quar <- df_all$._src_quar | (sub_m %in% c("Misidentification_Exclude_Ambiguous", "Unsequenced_Intergrade_Quarantine", "Inbound_Reassignment_Rejected"))
  prot_type_v <- .rec_is_protected_type(df_all)
  g_tier_v <- .rec_chr(df_all, c("geno_linkage_tier", "linkage_tier"), n)
  g_pred_v <- .rec_chr(df_all, c("geno_predicted_taxon"), n)
  g_prob_v <- .rec_num(df_all, c("geno_posterior_prob"), n)
  pl_v <- suppressWarnings(as.integer(.rec_num(df_all, c("voucher_ploidy_level"), n)))
  lat_v <- .rec_num(df_all, c("decimalLatitude", "latitude"), n)
  lon_v <- .rec_num(df_all, c("decimalLongitude", "longitude"), n)
  cent_v <- .rec_bool(df_all, "is_centroid_or_inst_coord", n)
  sens_v <- .rec_bool(df_all, "is_sensitive_locality", n)
  inst_v <- .rec_chr(df_all, c("institutionCode"), n)
  st_v <- .rec_chr(df_all, c("stateProvince"), n); cty_v <- .rec_chr(df_all, c("county"), n)
  rec_by_v <- .rec_chr(df_all, c("recordedBy"), n); rec_no_v <- .rec_chr(df_all, c("recordNumber"), n)

  peer_map <- list()
  if (is.data.frame(complex_peers_df) && nrow(complex_peers_df) > 0L &&
      all(c("species_standardized", "consensus_complex_id") %in% names(complex_peers_df))) {
    for (cid_l in unique(complex_peers_df$consensus_complex_id)) {
      sps <- unique(.rec_nz(complex_peers_df$species_standardized[complex_peers_df$consensus_complex_id == cid_l]))
      for (sp_x in sps) peer_map[[sp_x]] <- setdiff(sps, sp_x)
    }
  }
  all_anchor_cats <- unique(unlist(lapply(seq_len(nrow(concepts_df)), function(i) .rec_parse_set(concepts_df$anchor_catalog_numbers[i]))))

  eval_one <- function(ci) {
    had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    old_seed <- if (had_seed) get(".Random.seed", envir = .GlobalEnv, inherits = FALSE) else NULL
    on.exit({
      if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
      else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
    }, add = TRUE)
    set.seed(as.integer(seed) + as.integer(ci))

    cr <- concepts_df[ci, , drop = FALSE]
    cid <- .rec_nz(cr$concept_id[1L]); s_stage <- .rec_nz(cr$source_stage[1L])
    t_lbl <- .rec_nz(cr$target_taxon_label[1L]); f_name <- .rec_nz(cr$formal_or_provisional_name[1L])
    par_sp <- .rec_nz(cr$parent_species[1L]); verd <- .rec_nz(cr$taxonomic_verdict[1L])
    is_pub <- isTRUE(as.logical(cr$is_published_name[1L]))
    anc_cats <- .rec_parse_set(cr$anchor_catalog_numbers[1L])
    own_typ_cats <- .rec_parse_set(if ("type_catalog_numbers" %in% names(cr)) cr$type_catalog_numbers[1L] else "")
    aut_cats <- .rec_parse_set(if ("post_pub_autonym_catalog_numbers" %in% names(cr)) cr$post_pub_autonym_catalog_numbers[1L] else "")
    ent_cyto <- if ("entity_cytotype" %in% names(cr)) suppressWarnings(as.integer(gsub("[^0-9]", "", .rec_nz(cr$entity_cytotype[1L])))) else NA_integer_

    idx_anc <- which(cat_v %in% anc_cats)
    rival_cats <- setdiff(all_anchor_cats, anc_cats)
    idx_par <- which(sp_v == par_sp & !is_quar & !is_taph & !(cat_v %in% c(anc_cats, rival_cats)))
    if (length(idx_anc) < 2L || length(idx_par) < 4L) return(list(q = empty_q, n_screened = 0L))

    peers <- setdiff(unique(c(peer_map[[par_sp]], .rec_parse_set(if ("complex_peer_species" %in% names(cr)) cr$complex_peer_species[1L] else ""))), c("", par_sp))
    idx_peer <- which((sp_v %in% peers) & !is_quar & !is_taph & !(cat_v %in% c(anc_cats, rival_cats)))
    idx_quar <- which(is_quar & !is_taph & (sp_v %in% c(par_sp, peers, "", "Unknown", "Unassigned_Packera")) & !(cat_v %in% c(anc_cats, rival_cats)))
    cand_pool <- unique(c(idx_par, idx_peer, idx_quar))
    cand_pool <- cand_pool[!(prot_type_v[cand_pool] & !(cat_v[cand_pool] %in% own_typ_cats))]
    if (length(cand_pool) == 0L) return(list(q = empty_q, n_screened = 0L))

    idx_tr <- c(idx_par, idx_anc); y_tr <- c(rep(0L, length(idx_par)), rep(1L, length(idx_anc)))
    feat_cols <- .rec_select_features(df_all, idx_tr)
    if (length(feat_cols) < 2L) return(list(q = empty_q, n_screened = length(cand_pool)))

    X_all <- .rec_build_X(df_all, feat_cols)
    X_tr <- X_all[idx_tr, , drop = FALSE]
    X_ref_pool <- X_all[!is_quar & !is_taph & !(cat_v %in% anc_cats), , drop = FALSE]

    blks <- .rec_deme_blocks(df_all, idx_tr)
    u_b0 <- unique(blks[y_tr == 0L]); u_b1 <- unique(blks[y_tr == 1L])
    k_f <- max(2L, min(5L, length(u_b0), length(u_b1)))
    f_b0 <- stats::setNames(((seq_along(u_b0) - 1L) %% k_f) + 1L, u_b0)
    f_b1 <- stats::setNames(((seq_along(u_b1) - 1L) %% k_f) + 1L, u_b1)
    fold_id <- ifelse(y_tr == 0L, f_b0[blks], f_b1[blks])

    oof_prob <- rep(NA_real_, length(idx_tr)); oof_bf <- rep(NA_real_, length(idx_tr)); oof_d2 <- rep(NA_real_, length(idx_tr))
    for (fk in seq_len(k_f)) {
      te <- which(fold_id == fk); tr <- which(fold_id != fk)
      if (length(te) == 0L || sum(y_tr[tr] == 1L) < 1L || sum(y_tr[tr] == 0L) < 2L) next
      pf <- .rec_pred_shrinkage_cda(.rec_fit_shrinkage_cda(X_tr[tr, , drop = FALSE], y_tr[tr], X_pool_ref = X_ref_pool), X_tr[te, , drop = FALSE])
      oof_prob[te] <- pf$prob; oof_bf[te] <- pf$bf; oof_d2[te] <- pf$d2_target
    }
    full_m <- .rec_fit_shrinkage_cda(X_tr, y_tr, X_pool_ref = X_ref_pool)
    full_p <- .rec_pred_shrinkage_cda(full_m, X_all[cand_pool, , drop = FALSE])

    prob_c <- full_p$prob; bf_c <- full_p$bf; d2_c <- full_p$d2_target
    in_tr_m <- match(cand_pool, idx_tr)
    has_oof <- !is.na(in_tr_m) & is.finite(oof_prob[in_tr_m])
    prob_c[has_oof] <- oof_prob[in_tr_m[has_oof]]; bf_c[has_oof] <- oof_bf[in_tr_m[has_oof]]; d2_c[has_oof] <- oof_d2[in_tr_m[has_oof]]

    anc_d2_oof <- oof_d2[y_tr == 1L & is.finite(oof_d2)]
    q90_d2 <- if (length(anc_d2_oof) >= 5L) as.numeric(stats::quantile(anc_d2_oof, probs = 0.90, na.rm = TRUE, names = FALSE)) else as.numeric(stats::qchisq(0.90, df = length(feat_cols))) * full_m$scale_n1
    q95_d2 <- max(q90_d2, as.numeric(stats::qchisq(0.95, df = length(feat_cols))) * full_m$scale_n1)

    is_g1 <- g_tier_v[cand_pool] %in% c("G1_Direct_Voucher", "G1_Exsiccatae_Isoduplicate")
    g1_confirms <- is_g1 & is.finite(g_prob_v[cand_pool]) & (g_prob_v[cand_pool] >= 0.90) &
      (tolower(g_pred_v[cand_pool]) %in% tolower(c(t_lbl, f_name, cid, "Open_Set_Novel_Lineage")))
    g1_conflict <- is_g1 & is.finite(g_prob_v[cand_pool]) & (g_prob_v[cand_pool] >= 0.90) & !g1_confirms & nzchar(g_pred_v[cand_pool])
    cyto_conflict <- is.finite(ent_cyto) & is.finite(pl_v[cand_pool]) & (pl_v[cand_pool] != ent_cyto)

    sp_gate <- compute_scale_free_spatial_eco_gate_r(
      df_all, idx_anc, cand_pool, geno_g1_confirms = g1_confirms,
      proto_regs = .rec_parse_set(if ("protologue_ecoregions" %in% names(cr)) cr$protologue_ecoregions[1L] else ""),
      morph_hit_mask = is.finite(prob_c) & (prob_c >= 0.75)
    )
    src_pool <- ifelse(cand_pool %in% idx_quar, "Quarantined_NonTaphonomic", ifelse(cand_pool %in% idx_peer, "Complex_Peer", "Parent_Binomial"))

    prob_by_all <- rep(NA_real_, n); prob_by_all[cand_pool] <- prob_c; prob_by_all[idx_anc] <- 1.0
    mr_stat <- vapply(seq_along(cand_pool), function(k) {
      ri <- cand_pool[k]; sibs <- which(cat_v == cat_v[ri] & pid_v != pid_v[ri])
      if (length(sibs) > 0L && any(is.finite(prob_by_all[sibs]) & prob_by_all[sibs] < 0.50)) "Mixed_Mount_Partial_Annotation" else "Single_or_Concordant_Mount"
    }, character(1L))

    keep_rows <- list()
    for (k in seq_along(cand_pool)) {
      if (g1_conflict[k] || cyto_conflict[k]) next
      pk <- prob_c[k]; bfk <- bf_c[k]; d2k <- d2_c[k]
      if (!is.finite(pk) || pk < 0.75) next
      ri <- cand_pool[k]
      is_gold <- (tier_v[ri] == "Tier_1_Gold")
      gold_conflict <- is_gold && ((cat_v[ri] %in% aut_cats) || (src_pool[k] == "Complex_Peer")) && !g1_confirms[k]
      is_mixed <- (mr_stat[k] == "Mixed_Mount_Partial_Annotation")
      uncorr_disj <- isTRUE(sp_gate$is_spatial_disjunct[k]) && !isTRUE(sp_gate$corroborated_disjunct[k])
      eco_bad <- is.finite(sp_gate$edaphic_z[k]) && (sp_gate$edaphic_z[k] > 3.5) && !g1_confirms[k]

      high_ok <- (pk >= 0.90) && (bfk >= 10.0) && (d2k <= q90_d2) && !gold_conflict && !is_mixed && !uncorr_disj && !eco_bad
      cand_ok <- (pk >= 0.75) && ((bfk >= 3.0 && d2k <= q95_d2) || pk >= 0.90)
      if (!high_ok && !cand_ok) next

      reasons <- c(if (gold_conflict) "Audit_Only_Gold_Conflict", if (uncorr_disj) "Disjunct_Range_Extension_Review",
                   if (is_mixed) "Mixed_Mount_Partial_Annotation", if (eco_bad) "Edaphic_Envelope_Review")
      keep_rows[[length(keep_rows) + 1L]] <- data.frame(
        concept_id = cid, source_stage = s_stage, target_taxon_label = t_lbl,
        formal_or_provisional_name = if (nzchar(f_name)) f_name else t_lbl,
        parent_species = par_sp, taxonomic_verdict = verd, is_published_name = is_pub,
        catalogNumber = cat_v[ri], plant_individual_id = pid_v[ri], institutionCode = inst_v[ri],
        original_taxon = sp_v[ri], determiner_tier = tier_v[ri], source_pool = src_pool[k],
        annotation_tier = if (high_ok) "High_Confidence_Annotation_Reassign" else "Candidate_Paratype_Manual_Review",
        review_reason = if (high_ok) "All_Gates_Passed" else if (length(reasons) > 0L) paste(reasons, collapse = ";") else "Moderate_Posterior_or_Conformal_Margin",
        multiramet_sheet_status = mr_stat[k], oof_posterior_prob = round(pk, 4), bf_target_vs_given = round(bfk, 3),
        conformal_mahal_d2 = round(d2k, 3), conformal_threshold_90 = round(q90_d2, 3),
        min_anchor_dist_km = sp_gate$min_d_km[k], adaptive_radius_km = sp_gate$adaptive_radius_km,
        spatial_gate_mode = sp_gate$gate_mode, spatial_gate_status = sp_gate$spatial_status[k],
        local_cluster_gatherings = sp_gate$local_cluster_gatherings[k], edaphic_z = sp_gate$edaphic_z[k],
        clim_z = sp_gate$clim_z[k], enter_verified_eoo = isTRUE(high_ok) && !cent_v[ri] && is.finite(lat_v[ri]) && is.finite(lon_v[ri]),
        decimalLatitude = lat_v[ri], decimalLongitude = lon_v[ri], is_centroid_or_inst_coord = cent_v[ri],
        is_sensitive_locality = sens_v[ri], stateProvince = st_v[ri], county = cty_v[ri],
        recordedBy = rec_by_v[ri], recordNumber = rec_no_v[ri], stringsAsFactors = FALSE
      )
    }
    list(q = if (length(keep_rows) > 0L) do.call(rbind, keep_rows) else empty_q, n_screened = length(cand_pool))
  }

  n_c <- nrow(concepts_df)
  nw <- if (n_c >= 2L && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(64L, n_c) else 1L
  outs <- if (nw > 1L && exists("plantmatics_par_lapply", mode = "function")) {
    plantmatics_par_lapply(seq_len(n_c), eval_one, mc.cores = nw, mc.preschedule = FALSE)
  } else lapply(seq_len(n_c), eval_one)

  q_list <- Filter(function(x) is.data.frame(x$q) && nrow(x$q) > 0L, outs)
  q_all <- if (length(q_list) > 0L) do.call(rbind, lapply(q_list, `[[`, "q")) else empty_q
  if (nrow(q_all) > 0L) {
    ord_q <- order(-(q_all$annotation_tier == "High_Confidence_Annotation_Reassign"), -q_all$oof_posterior_prob, -q_all$bf_target_vs_given, q_all$concept_id, q_all$catalogNumber)
    q_all <- q_all[ord_q, , drop = FALSE]
    q_all <- q_all[!duplicated(paste(q_all$catalogNumber, q_all$plant_individual_id, sep = "||")), , drop = FALSE]
    q_all <- q_all[order(q_all$institutionCode, -(q_all$annotation_tier == "High_Confidence_Annotation_Reassign"), -q_all$oof_posterior_prob, q_all$catalogNumber), , drop = FALSE]
    rownames(q_all) <- NULL
  }

  sum_rows <- lapply(seq_len(n_c), function(i) {
    cid <- .rec_nz(concepts_df$concept_id[i])
    sub_q <- if (nrow(q_all) > 0L) q_all[q_all$concept_id == cid, , drop = FALSE] else empty_q
    data.frame(
      concept_id = cid, source_stage = .rec_nz(concepts_df$source_stage[i]),
      target_taxon_label = .rec_nz(concepts_df$target_taxon_label[i]), parent_species = .rec_nz(concepts_df$parent_species[i]),
      n_screened = as.integer(outs[[i]]$n_screened),
      n_high_confidence = sum(sub_q$annotation_tier == "High_Confidence_Annotation_Reassign"),
      n_manual_review = sum(sub_q$annotation_tier == "Candidate_Paratype_Manual_Review"),
      n_disjunct_review = sum(grepl("Disjunct_Range_Extension_Review", sub_q$review_reason)),
      n_county_only_recruits = sum(sub_q$annotation_tier == "High_Confidence_Annotation_Reassign" & sub_q$spatial_gate_status == "Ungeoreferenced_County_Only"),
      stringsAsFactors = FALSE
    )
  })
  list(annotation_queue = q_all, concept_summary = do.call(rbind, sum_rows))
}
