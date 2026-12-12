if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/synthesis/discovery/step07_historical_infraspecific_audit.R
# Stage 6B Multi-Organ Mondrian Conformal & Integrative Wettstein Resurrection Engine.
# Evaluates each historical variety, subspecies, and lumped heterotypic basionym
# via fold-internal gathering-blocked OOF Shrinkage CDA + Platt Calibration,
# Mondrian conformal singleton separation + Zapata-Jimenez (beta, gamma) tolerance,
# regime-aware non-clinal step-shift testing, OOF ridgeline sympatric multimodality,
# and locked 4-tier taxonomic verdicts.
# Pure POSIX ERE compliant (zero Perl escapes).
# ==============================================================================

STAGE06B_ORGAN_BLOCKS <- list(
  Basal_Outline_Topology = c(
    "PC1", "PC2", "PC3", "PC4", "ECT_PC1", "ECT_PC2", "ECT_PC3", "ECT_PC4",
    "aspect_ratio", "basal_cordate_index", "solidity", "margin_serration_index",
    "petiole_to_blade_ratio", "log_centsize_mm", "sinus_indentation_ratio", "lateral_lobe_count",
    "circularity", "PC5", "PC6", "ECT_PC5", "ECT_PC6", "ECT_PC7", "ECT_PC8"
  ),
  Vestiture_Photometry = c(
    "blade_cie_l_q85_sheet_delta", "vest_white_wool_frac", "vest_wool_whiteness_idx",
    "cauline_cie_l_q85_sheet_delta", "basal_to_cauline_wool_delta", "vest_gabor_fine"
  ),
  Vegetative_Habit = c(
    "stolon_bridge_score", "root_spread_ar", "plant_height_cm", "petiole_length_mm", "plant_height_mm"
  ),
  Capitulum_Corymb = c(
    "log1p_capitulum_count", "corymb_flatness_ratio", "involucre_height_mm",
    "phyllary_tip_melanism_l", "corymb_span_mm", "corymb_peduncle_spacing_mm"
  ),
  Cauline_Ontogeny = c(
    "dissection_index", "auriculate_clasping_score", "heteroblasty_ect_distance",
    "ontogeny_solidity_slope", "ontogeny_ar_slope", "ontogeny_efa_slope_pc1", "ontogeny_ect_slope_pc1"
  )
)

select_stage06b_multiorgan_features <- function(df, idx_tr) {
  all_c <- intersect(unique(unlist(STAGE06B_ORGAN_BLOCKS, use.names = FALSE)), names(df))
  if ("plant_height_cm" %in% all_c && "plant_height_mm" %in% all_c) all_c <- setdiff(all_c, "plant_height_mm")
  sparse_c <- c(STAGE06B_ORGAN_BLOCKS$Capitulum_Corymb, STAGE06B_ORGAN_BLOCKS$Vegetative_Habit, STAGE06B_ORGAN_BLOCKS$Cauline_Ontogeny)
  is_cal <- if ("is_calibrated_mm" %in% names(df)) (!is.na(df$is_calibrated_mm[idx_tr]) & as.logical(df$is_calibrated_mm[idx_tr])) else rep(FALSE, length(idx_tr))
  mm_c <- grep("_(mm|cm)$", all_c, value = TRUE)
  denom <- max(1L, length(idx_tr))
  cov_map <- numeric(0)
  for (cl in all_c) {
    v <- suppressWarnings(as.numeric(df[[cl]][idx_tr]))
    if (cl %in% mm_c) v[!is_cal] <- NA_real_
    fin <- v[is.finite(v)]
    min_cov <- if (cl %in% sparse_c) 0.25 else 0.50
    if (length(fin) >= 10L && (length(fin) / denom) >= min_cov && isTRUE(stats::sd(fin) > 1e-6)) {
      cov_map[cl] <- length(fin) / denom
    }
  }
  max_p <- max(3L, min(22L, floor(length(idx_tr) / 3L)))
  if (length(cov_map) <= max_p) return(names(cov_map))
  # Enforce quota-balanced representation across all 5 organ blocks before filling residual slots by coverage
  quotas <- c(Basal_Outline_Topology = 10L, Vestiture_Photometry = 3L, Vegetative_Habit = 3L, Capitulum_Corymb = 3L, Cauline_Ontogeny = 3L)
  keep <- character(0)
  for (bn in names(STAGE06B_ORGAN_BLOCKS)) {
    cand_b <- intersect(STAGE06B_ORGAN_BLOCKS[[bn]], names(cov_map))
    if (length(cand_b) == 0L) next
    keep <- c(keep, cand_b[seq_len(min(length(cand_b), quotas[[bn]]))])
  }
  keep <- unique(keep)
  if (length(keep) < max_p) {
    rem <- setdiff(names(cov_map), keep)
    if (length(rem) > 0L) keep <- c(keep, rem[order(-cov_map[rem])][seq_len(min(length(rem), max_p - length(keep)))])
  }
  utils::head(keep, max_p)
}

.fit_weighted_binary_cda_boost <- function(X_tr, y_tr, w_tr) {
  p <- ncol(X_tr)
  meds <- numeric(p); sds <- numeric(p)
  Z <- X_tr
  for (j in seq_len(p)) {
    vj <- Z[, j]; ok <- is.finite(vj)
    meds[j] <- if (any(ok)) stats::median(vj[ok]) else 0.0
    sj <- if (sum(ok) >= 2L) stats::sd(vj[ok]) else 1.0
    sds[j] <- if (is.finite(sj) && sj > 1e-6) sj else 1.0
    Z[!ok, j] <- meds[j]
    Z[, j] <- (Z[, j] - meds[j]) / sds[j]
  }
  i0 <- which(y_tr == 0L); i1 <- which(y_tr == 1L)
  w_clean <- ifelse(is.finite(w_tr) & w_tr > 0, w_tr, 0.50)
  w0 <- pmax(0.05, w_clean[i0]); w0 <- w0 / max(1e-8, sum(w0))
  w1 <- pmax(0.05, w_clean[i1]); w1 <- w1 / max(1e-8, sum(w1))
  m0 <- as.numeric(crossprod(w0, Z[i0, , drop = FALSE])); m0[!is.finite(m0)] <- 0.0
  m1 <- as.numeric(crossprod(w1, Z[i1, , drop = FALSE])); m1[!is.finite(m1)] <- 0.0

  Z0c <- sweep(Z[i0, , drop = FALSE], 2L, m0, "-")
  Z1c <- sweep(Z[i1, , drop = FALSE], 2L, m1, "-")
  S0 <- crossprod(Z0c * sqrt(w0))
  S1 <- crossprod(Z1c * sqrt(w1))
  Sp <- 0.5 * (S0 + S1)
  Sp[!is.finite(Sp)] <- 0.0
  lam <- min(0.60, max(0.10, as.numeric(p) / max(4.0, as.numeric(nrow(Z) - 2L))))
  d_sp <- diag(Sp); d_sp[!is.finite(d_sp) | d_sp < 1e-5] <- 1.0
  Sigma <- (1.0 - lam) * Sp + lam * diag(d_sp, nrow = p)
  Sigma_inv <- tryCatch(solve(Sigma), error = function(e) MASS::ginv(Sigma))

  dv <- m1 - m0
  w_lda <- as.numeric(Sigma_inv %*% dv)
  d2_raw <- max(0.0, sum(dv * w_lda))

  # Add lightweight non-linear stump-margin boost on top-3 univariate standardized traits for organ thresholds
  aucs <- vapply(seq_len(p), function(j) {
    rk <- rank(Z[, j], ties.method = "average")
    n1 <- length(i1); n0 <- length(i0)
    (sum(rk[i1]) - 0.5 * n1 * (n1 + 1.0)) / max(1.0, as.numeric(n1) * as.numeric(n0))
  }, numeric(1L))
  sep_str <- abs(aucs - 0.5) * 2.0
  top_j <- order(-sep_str)[seq_len(min(3L, p))]
  stump_cuts <- numeric(length(top_j)); stump_dirs <- numeric(length(top_j)); stump_wts <- numeric(length(top_j))
  for (ki in seq_along(top_j)) {
    jj <- top_j[ki]
    sc_k <- 0.5 * (stats::median(Z[i0, jj], na.rm = TRUE) + stats::median(Z[i1, jj], na.rm = TRUE))
    stump_cuts[ki] <- if (is.finite(sc_k)) sc_k else 0.0
    stump_dirs[ki] <- if (isTRUE(m1[jj] >= m0[jj])) 1.0 else -1.0
    stump_wts[ki] <- if (is.finite(sep_str[jj])) 0.35 * sep_str[jj] else 0.0
  }
  list(
    meds = meds, sds = sds, m0 = m0, m1 = m1, mid = 0.5 * (m0 + m1),
    Sigma_inv = Sigma_inv, w_lda = w_lda, d2_raw = d2_raw,
    top_j = top_j, stump_cuts = stump_cuts, stump_dirs = stump_dirs, stump_wts = stump_wts
  )
}

.predict_weighted_binary_cda_boost <- function(mdl, X_te) {
  p <- ncol(X_te); Z <- X_te
  for (j in seq_len(p)) {
    bad <- !is.finite(Z[, j]); if (any(bad)) Z[bad, j] <- mdl$meds[j]
    Z[, j] <- (Z[, j] - mdl$meds[j]) / mdl$sds[j]
  }
  lin_logit <- as.numeric(sweep(Z, 2L, mdl$mid, "-") %*% mdl$w_lda)
  boost_term <- rep(0.0, nrow(Z))
  for (ki in seq_along(mdl$top_j)) {
    jj <- mdl$top_j[ki]
    boost_term <- boost_term + mdl$stump_wts[ki] * tanh(1.5 * mdl$stump_dirs[ki] * (Z[, jj] - mdl$stump_cuts[ki]))
  }
  tot_logit <- pmax(-25.0, pmin(25.0, lin_logit + boost_term))
  prob1 <- 1.0 / (1.0 + exp(-tot_logit))
  d2_0 <- pmax(0.0, rowSums((sweep(Z, 2L, mdl$m0, "-") %*% mdl$Sigma_inv) * sweep(Z, 2L, mdl$m0, "-")))
  d2_1 <- pmax(0.0, rowSums((sweep(Z, 2L, mdl$m1, "-") %*% mdl$Sigma_inv) * sweep(Z, 2L, mdl$m1, "-")))
  list(prob_cand = prob1, score = tot_logit, pred = as.integer(prob1 >= 0.50), d2_ss = d2_0, d2_cand = d2_1)
}

.test_sympatric_bimodality_r <- function(scores_sym, n_boot = 99L, seed = 42L) {
  if (!exists("test_oof_ridgeline_multimodality_r", mode = "function") && file.exists("plantmatics/synthesis/triage/step07_conformal_cline_utils.R")) {
    source("plantmatics/synthesis/triage/step07_conformal_cline_utils.R")
  }
  test_oof_ridgeline_multimodality_r(scores_sym, n_boot = n_boot, seed = seed)
}

.CURRENTLY_RECOGNIZED_STATUS_MAP_S06B <- c(
  packera_paupercula__appalachiana = "Currently_Recognized_Variety",
  packera_paupercula__savannarum = "Currently_Recognized_Variety",
  packera_paupercula__pseudotomentosa = "Currently_Recognized_Variety",
  packera_pseudaurea__semicordata = "Currently_Recognized_Variety",
  packera_pseudaurea__flavula = "Currently_Recognized_Variety",
  packera_bolanderi__harfordii = "Currently_Recognized_Variety",
  packera_eurycephala__lewisrosei = "Currently_Recognized_Variety",
  packera_neomexicana__metcalfei = "Currently_Recognized_Variety",
  packera_neomexicana__mutabilis = "Currently_Recognized_Variety",
  packera_neomexicana__toumeyi = "Currently_Recognized_Variety",
  packera_hyperborealis__wrangelica = "Currently_Recognized_Subspecies"
)

.resolve_current_taxonomic_status_s06b <- function(concept_row, cid) {
  raw_st <- if ("current_taxonomic_status" %in% names(concept_row)) .nz_infra(concept_row$current_taxonomic_status[1L]) else ""
  if (nzchar(raw_st)) return(raw_st)
  if (cid %in% names(.CURRENTLY_RECOGNIZED_STATUS_MAP_S06B)) return(unname(.CURRENTLY_RECOGNIZED_STATUS_MAP_S06B[[cid]]))
  "Historical_Synonym"
}

evaluate_single_historical_concept_r <- function(df, concept_row, pu_part, focal_taxon, seed = 42L) {
  cid <- as.character(concept_row$concept_id[1L])
  canon <- as.character(concept_row$canonical_concept[1L])
  cur_status <- .resolve_current_taxonomic_status_s06b(concept_row, cid)
  is_cur_rec <- grepl("^Currently_Recognized", cur_status)
  dd_verdict <- if (is_cur_rec) "Data_Deficient_Maintain_Current_Status" else "Data_Deficient_Needs_Types_or_Topotypes"
  rec_var <- .nz_infra(concept_row$recommended_packera_var_name[1L])
  if (!nzchar(rec_var)) rec_var <- canon
  nom_act <- .nz_infra(concept_row$nomenclatural_action_needed[1L])
  pub_yr <- suppressWarnings(as.integer(concept_row$publication_year[1L]))

  idx_c <- pu_part$idx_cand; idx_s <- pu_part$idx_ss; idx_u <- pu_part$idx_usym
  nc <- length(idx_c); ns <- length(idx_s)

  base_out <- function(verdict_lbl, cand_sp_pend = FALSE, oof_c = NA_real_, oof_s = NA_real_,
                       rep_min = NA_real_, dm = NA_real_, conf_s = NA_real_, conf_a20 = NA_real_, zj50_tol = NA_real_, zj_tol = NA_real_,
                       dm_p = NA_real_, cl_p = NA_real_, cl_eta = NA_real_, n_iqr = 0L, top_tr = "",
                       de = NA_real_, dc = NA_real_, eq_q = NA_real_, np_p = NA_real_, eco_pur = NA_real_, gap_k = NA_real_,
                       ddoy = NA_real_, ph_q = NA_real_, cyto_b = FALSE, gdi_m = NA_real_, sym_bi = FALSE) {
    data.frame(
      concept_id = cid, parent_species = focal_taxon, canonical_concept = canon,
      current_taxonomic_status = cur_status,
      recommended_packera_var_name = rec_var, nomenclatural_action_needed = nom_act,
      publication_year = pub_yr, anchor_mode = pu_part$anchor_mode,
      physical_only_status = pu_part$physical_only_status,
      n_physical_sheets = pu_part$n_phys_sheets, n_physical_otus = pu_part$n_phys_otus,
      n_topotype_otus = pu_part$n_topo_otus, n_cand_anchors = nc, n_ss_anchors = ns,
      n_sympatric_unlabeled = length(idx_u), n_type_vouchers = length(pu_part$cand_type_cats),
      cand_oof_recall = round(oof_c, 4), ss_oof_recall = round(oof_s, 4),
      min_group_oof_recall = round(min(oof_c, oof_s), 4),
      fertile_min_oof_recall = round(rep_min, 4), mahalanobis_d = round(dm, 3),
      conformal_singleton_sep_rate = round(conf_s, 4), conformal_singleton_sep_rate_a20 = round(conf_a20, 4),
      zj_tol_sep_50 = round(zj50_tol, 4), zj_multivar_tol_sep = round(zj_tol, 4),
      morph_deme_perm_p = round(dm_p, 4), non_clinal_step_p = round(cl_p, 4),
      partial_lineage_eta2 = round(cl_eta, 4), n_non_overlapping_iqr_traits = as.integer(n_iqr),
      top_diagnostic_traits = top_tr, d_edaph = round(de, 3), d_clim = round(dc, 3),
      edaphic_deme_perm_q = signif(eq_q, 4), nunes_pearson_p = if (is.finite(np_p)) round(np_p, 4) else NA_real_,
      ecoregion_sorting_purity = round(eco_pur, 3),
      min_gap_km = round(gap_k, 1), abs_delta_hopkins_doy = round(ddoy, 1),
      pheno_deme_perm_q = signif(ph_q, 4), has_cytotype_barrier = isTRUE(cyto_b),
      median_coalescent_gdi = round(gdi_m, 4), sympatric_bimodal_isolated = isTRUE(sym_bi),
      candidate_species_pending_dna = isTRUE(cand_sp_pend),
      merged_into_priority_concept = "", merged_heterotypic_synonyms = "",
      matched_stage6a_ecotype = "", taxonomic_verdict = verdict_lbl,
      stringsAsFactors = FALSE
    )
  }

  n_cand_sheets <- length(unique(.nz_infra(df$catalogNumber[idx_c])))
  n_ss_sheets <- length(unique(.nz_infra(df$catalogNumber[idx_s])))
  if (n_cand_sheets < 8L || n_ss_sheets < 10L) {
    return(list(
      audit_row = base_out(dd_verdict),
      key_df = data.frame(), det_df = data.frame(), plot_data = NULL
    ))
  }

  if (!exists("compute_mondrian_conformal_separation_r", mode = "function") && file.exists("plantmatics/synthesis/triage/step07_conformal_cline_utils.R")) {
    source("plantmatics/synthesis/triage/step07_conformal_cline_utils.R")
  }
  idx_tr <- c(idx_s, idx_c)
  y_tr <- c(rep(0L, ns), rep(1L, nc))
  w_tr <- c(pu_part$w_ss, pu_part$w_cand)
  all_org_cols <- intersect(unique(unlist(STAGE06B_ORGAN_BLOCKS, use.names = FALSE)), names(df))
  feat_cols <- select_stage06b_multiorgan_features(df, idx_tr)
  if (length(feat_cols) < 2L) {
    return(list(
      audit_row = base_out(dd_verdict),
      key_df = data.frame(), det_df = data.frame(), plot_data = NULL
    ))
  }

  # Gathering + 15 km spatial-deme blocked 5-fold CV (fold-internal feature selection & weighting)
  dm_all <- build_15km_deme_ids_s07(df)
  blk_tr <- dm_all[idx_tr]
  lat_all <- if ("decimalLatitude" %in% names(df)) suppressWarnings(as.numeric(df$decimalLatitude)) else rep(NA_real_, nrow(df))
  lon_all <- if ("decimalLongitude" %in% names(df)) suppressWarnings(as.numeric(df$decimalLongitude)) else rep(NA_real_, nrow(df))

  set.seed(as.integer(seed))
  fold_id <- integer(length(idx_tr))
  for (cl_v in c(0L, 1L)) {
    loc <- which(y_tr == cl_v); blks <- unique(blk_tr[loc])
    kf <- min(5L, length(blks))
    if (kf >= 2L) {
      b_map <- stats::setNames(((seq_along(blks) - 1L) %% kf) + 1L, sample(blks))
      fold_id[loc] <- b_map[blk_tr[loc]]
    } else {
      fold_id[loc] <- ((seq_along(loc) - 1L) %% min(5L, length(loc))) + 1L
    }
  }

  is_cal_all <- if ("is_calibrated_mm" %in% names(df)) (!is.na(df$is_calibrated_mm) & as.logical(df$is_calibrated_mm)) else rep(FALSE, nrow(df))
  mm_all <- grep("_(mm|cm)$", all_org_cols, value = TRUE)
  X_pool <- as.matrix(sapply(all_org_cols, function(cl) {
    vv <- suppressWarnings(as.numeric(df[[cl]]))
    if (cl %in% mm_all) vv[!is_cal_all] <- NA_real_
    vv
  }))
  if (is.null(dim(X_pool))) X_pool <- matrix(X_pool, nrow = nrow(df))
  colnames(X_pool) <- all_org_cols

  oof_sc <- rep(NA_real_, length(idx_tr)); oof_d2 <- rep(NA_real_, length(idx_tr))
  for (f in sort(unique(fold_id))) {
    te <- which(fold_id == f); tr <- which(fold_id != f)
    if (sum(y_tr[tr] == 0L) < 3L || sum(y_tr[tr] == 1L) < 3L) next
    f_cols <- select_stage06b_multiorgan_features(df, idx_tr[tr])
    if (length(f_cols) < 2L) f_cols <- feat_cols
    mf <- .fit_weighted_binary_cda_boost(X_pool[idx_tr[tr], f_cols, drop = FALSE], y_tr[tr], w_tr[tr])
    pf <- .predict_weighted_binary_cda_boost(mf, X_pool[idx_tr[te], f_cols, drop = FALSE])
    oof_sc[te] <- pf$score
    oof_d2[te] <- ifelse(y_tr[te] == 1L, pf$d2_cand, pf$d2_ss)
  }

  platt <- calibrate_oof_platt_probs_r(oof_sc, y_tr)
  oof_prob <- platt$probs_oof
  cand_rec <- mean(oof_prob[y_tr == 1L] >= 0.50, na.rm = TRUE)
  ss_rec <- mean(oof_prob[y_tr == 0L] < 0.50, na.rm = TRUE)
  min_rec <- min(cand_rec, ss_rec)

  cap_tr <- if ("log1p_capitulum_count" %in% names(df)) suppressWarnings(as.numeric(df$log1p_capitulum_count[idx_tr])) else rep(NA_real_, length(idx_tr))
  fert_m <- is.finite(cap_tr) & (cap_tr > 0.0) & is.finite(oof_prob)
  fert_min <- if (sum(fert_m & y_tr == 1L) >= 5L && sum(fert_m & y_tr == 0L) >= 5L) {
    min(mean(oof_prob[fert_m & y_tr == 1L] >= 0.50), mean(oof_prob[fert_m & y_tr == 0L] < 0.50))
  } else NA_real_

  X_tr <- X_pool[idx_tr, feat_cols, drop = FALSE]
  mdl_full <- .fit_weighted_binary_cda_boost(X_tr, y_tr, w_tr)
  pr_all <- .predict_weighted_binary_cda_boost(mdl_full, X_pool[, feat_cols, drop = FALSE])
  pr_all$prob_cand <- platt$predict_fn(pr_all$score)
  d2_bc <- max(0.0, mdl_full$d2_raw - ncol(X_tr) * (1.0 / max(2L, ns) + 1.0 / max(2L, nc)))
  d_mah <- sqrt(d2_bc)

  # Rank-stratified Mondrian conformal (alpha=0.20 varieties, alpha=0.10 species) + Zapata-Jimenez (beta=0.50/0.75) + non-clinal step test
  p_mat_oof <- cbind(ss = 1.0 - oof_prob, cand = oof_prob)
  y_lbl_oof <- ifelse(y_tr == 1L, "cand", "ss")
  conf_6b <- compute_mondrian_conformal_separation_r(p_mat_oof, y_lbl_oof, classes = c("ss", "cand"), alpha = 0.10)
  conf_6b_a20 <- compute_mondrian_conformal_separation_r(p_mat_oof, y_lbl_oof, classes = c("ss", "cand"), alpha = 0.20)
  conf_sing <- if (is.finite(conf_6b$min_singleton_rate)) conf_6b$min_singleton_rate else conf_6b$global_singleton_rate
  conf_sing_a20 <- if (is.finite(conf_6b_a20$min_singleton_rate)) conf_6b_a20$min_singleton_rate else conf_6b_a20$global_singleton_rate
  zj50 <- compute_zapata_jimenez_multivar_tolerance_r(oof_sc, y_lbl_oof, "ss", "cand", beta = 0.50, gamma = 0.95)
  zj75 <- compute_zapata_jimenez_multivar_tolerance_r(oof_sc, y_lbl_oof, "ss", "cand", beta = 0.75, gamma = 0.95)
  morph_dm_p <- deme_blocked_perm_test_2group_r(oof_sc, y_tr, blk_tr, is_circular = FALSE, n_perm = 199L, seed = seed)
  el_v <- if ("elevation_m" %in% names(df)) suppressWarnings(as.numeric(df$elevation_m[idx_tr])) else NULL
  b1_v <- if ("bio1_temp_mean" %in% names(df)) suppressWarnings(as.numeric(df$bio1_temp_mean[idx_tr])) else if ("bio1" %in% names(df)) suppressWarnings(as.numeric(df$bio1[idx_tr])) else NULL
  b12_v <- if ("bio12_precip_annual" %in% names(df)) suppressWarnings(as.numeric(df$bio12_precip_annual[idx_tr])) else if ("bio12" %in% names(df)) suppressWarnings(as.numeric(df$bio12[idx_tr])) else NULL
  allo_6b <- if (exists("evaluate_biological_allopatry_barrier_r", mode = "function")) {
    tryCatch(evaluate_biological_allopatry_barrier_r(cbind(lon_all[idx_s], lat_all[idx_s]), cbind(lon_all[idx_c], lat_all[idx_c]), focal_taxon = focal_taxon, env_a = df[idx_s, , drop = FALSE], env_b = df[idx_c, , drop = FALSE]), error = function(e) NULL)
  } else NULL
  cline_6b <- test_regime_aware_non_clinal_step_r(oof_sc, y_tr, lat_all[idx_tr], lon_all[idx_tr], elev = el_v, bio1 = b1_v, bio12 = b12_v, deme_ids = blk_tr, is_allopatric_barrier = if (!is.null(allo_6b)) isTRUE(allo_6b$is_verified_biological_allopatry) else NULL, n_perm = 199L, seed = seed)

  # Key traits & IQR non-overlap (strictly descriptive Herbarium Key Utility)
  lin_lbl <- rep(NA_character_, nrow(df))
  lin_lbl[idx_s] <- paste0(focal_taxon, " (s.s.)")
  lin_lbl[idx_c] <- rec_var
  key_sub <- if (exists("build_dichotomous_key_table", mode = "function")) build_dichotomous_key_table(df, lin_lbl) else data.frame()
  if (nrow(key_sub) > 0L) key_sub$concept_id <- cid
  n_iqr <- if (nrow(key_sub) > 0L && "has_non_overlapping_iqr" %in% names(key_sub)) sum(key_sub$has_non_overlapping_iqr %in% TRUE) else 0L
  top_tr <- if (nrow(key_sub) > 0L) paste(utils::head(key_sub$trait_name, 3L), collapse = ";") else ""

  # Ecological, biogeographic, active-anthesis phenological, cytological, & budding-aware genomic streams
  pw_seed <- data.frame(lineage_a = paste0(focal_taxon, " (s.s.)"), lineage_b = rec_var, stringsAsFactors = FALSE)
  pw_eco <- if (exists("augment_pairwise_niche_and_pheno", mode = "function")) augment_pairwise_niche_and_pheno(df, lin_lbl, pw_seed) else pw_seed
  de <- if ("d_edaph" %in% names(pw_eco)) as.numeric(pw_eco$d_edaph[1L]) else NA_real_
  dc <- if ("d_clim" %in% names(pw_eco)) as.numeric(pw_eco$d_clim[1L]) else NA_real_
  gap_k <- if ("min_interlineage_gap_km" %in% names(pw_eco)) as.numeric(pw_eco$min_interlineage_gap_km[1L]) else NA_real_
  ddoy <- if ("delta_hopkins_doy_days" %in% names(pw_eco)) as.numeric(pw_eco$delta_hopkins_doy_days[1L]) else NA_real_

  ed_flag_6b <- if ("is_edaphic_eligible_coord" %in% names(df)) (!is.na(df$is_edaphic_eligible_coord) & as.logical(df$is_edaphic_eligible_coord)) else rep(TRUE, nrow(df))
  cent_6b <- if ("is_centroid_or_inst_coord" %in% names(df)) (!is.na(df$is_centroid_or_inst_coord) & toupper(trimws(as.character(df$is_centroid_or_inst_coord))) %in% c("1", "1.0", "TRUE", "T", "YES")) else rep(FALSE, nrow(df))
  unc_c6 <- if ("coordinateUncertaintyInMeters" %in% names(df)) "coordinateUncertaintyInMeters" else if ("coordinateUncertainty" %in% names(df)) "coordinateUncertainty" else ""
  ed_ok_all <- if (nzchar(unc_c6)) {
    uv6 <- suppressWarnings(as.numeric(df[[unc_c6]]))
    ok_d6 <- !cent_6b & is.finite(uv6) & (uv6 > 0.0) & (uv6 <= 2500.0)
    if (any(ok_d6)) ok_d6 | (ed_flag_6b & !cent_6b) else (ed_flag_6b & !cent_6b)
  } else (ed_flag_6b & !cent_6b)
  ed_cols <- intersect(c("outcrop_ler_10km", "ssurgo_disk_outcrop_prob", "lithic_outcrop_index", "dtb_abs_cm_250m", "sedimentary_thickness_m", "soil_ca_mg_molar_ratio", "fine_soil_ph", "fine_soil_sand", "wetland_seepage_index", "fine_bedrock_depth_cm", "topo_tpi_100m", "topo_tpi_1000m"), names(df))
  ed_ps <- vapply(ed_cols, function(cl) {
    vv <- suppressWarnings(as.numeric(df[[cl]][idx_tr]))
    vv[!ed_ok_all[idx_tr]] <- NA_real_
    deme_blocked_perm_test_2group_r(vv, y_tr, blk_tr, is_circular = FALSE, n_perm = 199L, seed = seed)
  }, numeric(1L))
  eq_q <- if (any(is.finite(ed_ps))) min(stats::p.adjust(ed_ps[is.finite(ed_ps)], method = "BH")) else NA_real_
  np_p <- NA_real_
  if (!exists("run_nunes_pearson_biogeographic_null", mode = "function") && file.exists("plantmatics/ecology/niche_and_sdm/step05_nunes_pearson_null.R")) source("plantmatics/ecology/niche_and_sdm/step05_nunes_pearson_null.R")
  if (exists("run_nunes_pearson_biogeographic_null", mode = "function") && length(ed_cols) >= 1L) {
    X_np <- as.matrix(sapply(ed_cols, function(cl) suppressWarnings(as.numeric(df[[cl]][idx_tr]))))
    if (is.null(dim(X_np))) X_np <- matrix(X_np, nrow = length(idx_tr), dimnames = list(NULL, ed_cols))
    ok_c <- apply(X_np, 2L, function(v) sum(is.finite(v)) >= 8L && isTRUE(stats::sd(v[is.finite(v)]) > 1e-8))
    if (any(ok_c)) {
      X_np <- X_np[, ok_c, drop = FALSE]
      for (j in seq_len(ncol(X_np))) { mj <- stats::median(X_np[is.finite(X_np[, j]), j]); X_np[!is.finite(X_np[, j]), j] <- if (is.finite(mj)) mj else 0.0 }
      np_r <- tryCatch(run_nunes_pearson_biogeographic_null(X_np, cbind(lon_all[idx_tr], lat_all[idx_tr]), ifelse(y_tr == 1L, "cand", "ss"), pred_cols = colnames(X_np), mode = "confirmatory", B = 59L, seed = seed), error = function(e) NULL)
      if (is.list(np_r) && is.finite(np_r$p_nunes)) np_p <- as.numeric(np_r$p_nunes)
    }
  }

  hop_v <- if ("hopkins_adjusted_doy" %in% names(df)) suppressWarnings(as.numeric(df$hopkins_adjusted_doy)) else rep(NA_real_, nrow(df))
  anth_v <- if ("is_active_anthesis" %in% names(df)) (!is.na(df$is_active_anthesis) & as.logical(df$is_active_anthesis)) else rep(TRUE, nrow(df))
  hop_tr <- ifelse(anth_v[idx_tr], hop_v[idx_tr], NA_real_)
  ph_q <- deme_blocked_perm_test_2group_r(hop_tr, y_tr, blk_tr, is_circular = TRUE, n_perm = 199L, seed = seed)

  reg_v <- if ("regional_group" %in% names(df)) .nz_infra(df$regional_group) else rep("", nrow(df))
  rc_ok <- reg_v[idx_c][nzchar(reg_v[idx_c]) & reg_v[idx_c] != "Unassigned"]
  rs_ok <- reg_v[idx_s][nzchar(reg_v[idx_s]) & reg_v[idx_s] != "Unassigned"]
  eco_pur <- if (length(rc_ok) >= 5L && length(rs_ok) >= 5L) {
    top_rc <- names(table(rc_ok)[table(rc_ok) >= max(2L, ceiling(0.20 * length(rc_ok)))])
    round(1.0 - mean(rs_ok %in% top_rc), 4)
  } else NA_real_

  pl_v <- if ("voucher_ploidy_level" %in% names(df)) suppressWarnings(as.integer(df$voucher_ploidy_level)) else rep(NA_integer_, nrow(df))
  plc <- unique(pl_v[idx_c][is.finite(pl_v[idx_c])]); pls <- unique(pl_v[idx_s][is.finite(pl_v[idx_s])])
  cyto_b <- (length(plc) >= 1L) && (length(pls) >= 1L) && (length(intersect(plc, pls)) == 0L)

  gdi_v <- if ("coalescent_gdi" %in% names(df)) suppressWarnings(as.numeric(df$coalescent_gdi)) else rep(NA_real_, nrow(df))
  gdi_m <- if (sum(is.finite(gdi_v[idx_c])) >= 2L) stats::median(gdi_v[idx_c], na.rm = TRUE) else NA_real_
  gdi_cls_v <- if ("gdi_classification" %in% names(df)) .nz_infra(df$gdi_classification[idx_c]) else character(0)
  is_bud_gdi <- length(gdi_cls_v) > 0L && any(grepl("Budding_or_Bottleneck", gdi_cls_v))

  # Zero-leakage OOF sympatric bimodality strictly inside physical contact zone (in_sym_zone)
  in_sym_v <- if (!is.null(pu_part$in_sym_zone) && length(pu_part$in_sym_zone) == nrow(df)) as.logical(pu_part$in_sym_zone) else rep(FALSE, nrow(df))
  sym_tr_loc <- which(in_sym_v[idx_tr] & is.finite(oof_sc))
  sym_u_idx <- idx_u[in_sym_v[idx_u]]
  sym_scores <- c(oof_sc[sym_tr_loc], pr_all$score[sym_u_idx])
  sym_test <- .test_sympatric_bimodality_r(sym_scores, n_boot = 99L, seed = seed)

  # Rank-stratified Mondrian conformal & Zapata-Jimenez verdicts + asymmetric 7-day spring-ephemeral corroborative phenology
  dm_p_ok <- !is.finite(morph_dm_p) || (morph_dm_p < 0.05)
  cline_ok <- isTRUE(cline_6b$non_clinal_pass)
  pass_var_morph <- dm_p_ok && cline_ok && ((is.finite(conf_sing_a20) && conf_sing_a20 >= 0.60) || (isTRUE(zj50$disjoint) && is.finite(conf_sing_a20) && conf_sing_a20 >= 0.50))
  pass_sp_morph <- dm_p_ok && cline_ok && ((is.finite(conf_sing) && conf_sing >= 0.85) || (isTRUE(zj75$disjoint) && is.finite(conf_sing) && conf_sing >= 0.70))
  has_eco_geo <- (is.finite(de) && de < 0.50) || (is.finite(eq_q) && eq_q < 0.05) ||
    (is.finite(eco_pur) && eco_pur >= 0.70) || (is.finite(gap_k) && gap_k >= 100.0) ||
    (is.finite(ddoy) && ddoy >= 7.0 && is.finite(ph_q) && ph_q < 0.05)
  sym_gdi_ok <- is.finite(gdi_m) && (gdi_m >= 0.50) && !is_bud_gdi
  bud_gdi_ok <- is_bud_gdi && pass_sp_morph && has_eco_geo
  has_repro_iso <- sym_gdi_ok || bud_gdi_ok || isTRUE(cyto_b) || isTRUE(sym_test$bimodal_isolated)

  # Symmetric promotion vs. demotion adjudication:
  # Promoting an unrecognized lineage/synonym requires strong affirmative divergence;
  # demoting a currently recognized variety (`Reduce_to_Synonymy`) requires equally rigorous
  # affirmative evidence of morphological, clinal, ecological, and reproductive equivalence.
  bal_oof_acc <- 0.5 * (cand_rec + ss_rec)
  n_dm_cand <- length(unique(blk_tr[y_tr == 1L]))
  n_dm_ss <- length(unique(blk_tr[y_tr == 0L]))
  n_blk_used <- sum(vapply(STAGE06B_ORGAN_BLOCKS, function(bc) any(bc %in% feat_cols), logical(1L)))
  n_blk_avail <- sum(vapply(STAGE06B_ORGAN_BLOCKS, function(bc) any(bc %in% all_org_cols), logical(1L)))
  demote_sample_ok <- (pu_part$anchor_mode == "Physical_Types_and_Slips") && (n_cand_sheets >= 12L) && (n_ss_sheets >= 15L) &&
    (n_dm_cand >= 4L) && (n_dm_ss >= 4L) && (n_blk_used >= min(3L, max(1L, n_blk_avail)))
  morph_null_or_cline <- (is.finite(morph_dm_p) && morph_dm_p >= 0.05) ||
    (!cline_ok && is.finite(cline_6b$non_clinal_step_p) && cline_6b$non_clinal_step_p >= 0.05 &&
       is.finite(cline_6b$partial_lineage_eta2) && cline_6b$partial_lineage_eta2 < 0.05)
  demote_morph_equiv <- is.finite(conf_sing) && (conf_sing < 0.25) &&
    is.finite(min_rec) && (min_rec < 0.60) && is.finite(bal_oof_acc) && (bal_oof_acc < 0.65) &&
    (n_iqr == 0L) && morph_null_or_cline
  demote_eco_equiv <- is.finite(de) && (de >= 0.50) && (!is.finite(eq_q) || eq_q >= 0.05) &&
    (!is.finite(dc) || dc >= 0.35) && (!is.finite(gap_k) || gap_k < 100.0) &&
    !(is.finite(ddoy) && ddoy >= 7.0 && is.finite(ph_q) && ph_q < 0.05)
  demote_ri_equiv <- !isTRUE(cyto_b) && !isTRUE(sym_test$bimodal_isolated) && (!is.finite(gdi_m) || gdi_m < 0.20)
  pass_demote_syn <- is_cur_rec && demote_sample_ok && demote_morph_equiv && demote_eco_equiv && demote_ri_equiv

  verdict <- if (pass_sp_morph && has_repro_iso && pu_part$anchor_mode == "Physical_Types_and_Slips") {
    if (is_cur_rec) "Elevate_to_Distinct_Species" else "Resurrect_as_Distinct_Species"
  } else if (pass_var_morph && has_eco_geo) {
    if (is_cur_rec) "Retain_Recognized_Variety" else "Resurrect_as_Valid_Variety"
  } else if (is_cur_rec) {
    if (pass_demote_syn) "Reduce_to_Synonymy" else "Retain_Recognized_Variety_Pending_Evidence"
  } else {
    "Retain_in_Synonymy"
  }
  sp_verdicts <- c("Resurrect_as_Distinct_Species", "Elevate_to_Distinct_Species")
  var_verdicts <- c("Retain_Recognized_Variety", "Resurrect_as_Valid_Variety", "Recognize_Valid_Variety")
  cand_sp_pend <- (verdict %in% var_verdicts) && pass_sp_morph && !is.finite(gdi_m)

  # Mondrian conformal inlier & curatorial determination ledger (calibrated posterior >= 0.90)
  q90_d2_cand <- stats::quantile(oof_d2[y_tr == 1L & is.finite(oof_d2)], probs = 0.90, na.rm = TRUE, names = FALSE)
  if (!is.finite(q90_d2_cand)) q90_d2_cand <- stats::qchisq(0.90, df = ncol(X_tr))
  det_df <- data.frame()
  if (verdict %in% c(sp_verdicts, var_verdicts) && length(idx_u) > 0L) {
    hit_u <- idx_u[is.finite(pr_all$prob_cand[idx_u]) & (pr_all$prob_cand[idx_u] >= 0.90) & (pr_all$d2_cand[idx_u] <= q90_d2_cand)]
    if (length(hit_u) > 0L) {
      det_df <- data.frame(
        catalogNumber = .nz_infra(df$catalogNumber[hit_u]),
        plant_individual_id = if ("plant_individual_id" %in% names(df)) df$plant_individual_id[hit_u] else 0L,
        institutionCode = if ("institutionCode" %in% names(df)) .nz_infra(df$institutionCode[hit_u]) else "",
        parent_species = focal_taxon,
        recommended_infraspecific_taxon = if (verdict %in% sp_verdicts) as.character(concept_row$basionym_name[1L]) else rec_var,
        taxonomic_verdict = verdict,
        posterior_prob = round(pr_all$prob_cand[hit_u], 4),
        conformal_mahal_d2 = round(pr_all$d2_cand[hit_u], 3),
        conformal_threshold_90 = round(q90_d2_cand, 3),
        stateProvince = if ("stateProvince" %in% names(df)) .nz_infra(df$stateProvince[hit_u]) else "",
        county = if ("county" %in% names(df)) .nz_infra(df$county[hit_u]) else "",
        stringsAsFactors = FALSE
      )
    }
  }

  plot_scores <- pr_all$score
  plot_scores[idx_tr[is.finite(oof_sc)]] <- oof_sc[is.finite(oof_sc)]
  list(
    audit_row = base_out(
      verdict, cand_sp_pend = cand_sp_pend, oof_c = cand_rec, oof_s = ss_rec,
      rep_min = fert_min, dm = d_mah, conf_s = conf_sing, conf_a20 = conf_sing_a20, zj50_tol = zj50$tol_sep_margin, zj_tol = zj75$tol_sep_margin,
      dm_p = morph_dm_p, cl_p = cline_6b$non_clinal_step_p, cl_eta = cline_6b$partial_lineage_eta2,
      n_iqr = n_iqr, top_tr = top_tr, de = de, dc = dc, eq_q = eq_q, np_p = np_p, eco_pur = eco_pur, gap_k = gap_k,
      ddoy = ddoy, ph_q = ph_q, cyto_b = cyto_b, gdi_m = gdi_m, sym_bi = sym_test$bimodal_isolated
    ),
    key_df = key_sub,
    det_df = det_df,
    plot_data = list(
      concept_id = cid, label = rec_var, verdict = verdict,
      idx_cand = idx_c, idx_ss = idx_s, idx_usym = idx_u,
      cand_type_cats = pu_part$cand_type_cats, hom_type_cats = pu_part$hom_type_cats,
      scores = plot_scores, prob_cand = pr_all$prob_cand, feat_cols = feat_cols
    )
  )
}
