if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: scripts/analysis/step07_historical_infraspecific_audit.R
# Stage 6B Multi-Organ 75%-Rule & Integrative Wettstein Resurrection Engine.
# Evaluates each historical variety, subspecies, and lumped heterotypic basionym
# via gathering-blocked weighted OOF Shrinkage CDA + Hybrid Margin Boosting,
# Mondrian conformal OSR projection on sympatric unlabeled queries (U_sym),
# sympatric bimodality testing, and locked 4-tier taxonomic verdicts.
# Pure POSIX ERE compliant (zero Perl escapes).
# ==============================================================================

STAGE06B_ORGAN_BLOCKS <- list(
  Basal_Outline_Topology = c(
    "PC1", "PC2", "PC3", "PC4", "PC5", "PC6",
    "ECT_PC1", "ECT_PC2", "ECT_PC3", "ECT_PC4", "ECT_PC5", "ECT_PC6", "ECT_PC7", "ECT_PC8",
    "solidity", "circularity", "aspect_ratio", "basal_cordate_index", "log_centsize_mm",
    "petiole_to_blade_ratio", "margin_serration_index", "sinus_indentation_ratio", "lateral_lobe_count"
  ),
  Cauline_Ontogeny = c(
    "ontogeny_solidity_slope", "ontogeny_ar_slope", "ontogeny_efa_slope_pc1",
    "ontogeny_ect_slope_pc1", "heteroblasty_ect_distance", "auriculate_clasping_score", "dissection_index"
  ),
  Vestiture_Photometry = c(
    "blade_cie_l_q85_sheet_delta", "cauline_cie_l_q85_sheet_delta", "basal_to_cauline_wool_delta",
    "vest_white_wool_frac", "vest_wool_whiteness_idx", "vest_gabor_fine"
  ),
  Vegetative_Habit = c(
    "stolon_bridge_score", "root_spread_ar", "plant_height_mm", "plant_height_cm", "petiole_length_mm"
  ),
  Capitulum_Corymb = c(
    "log1p_capitulum_count", "corymb_span_mm", "corymb_flatness_ratio",
    "corymb_peduncle_spacing_mm", "involucre_height_mm", "involucre_width_mm", "phyllary_tip_melanism_l"
  )
)

select_stage06b_multiorgan_features <- function(df, idx_tr) {
  all_c <- intersect(unique(unlist(STAGE06B_ORGAN_BLOCKS, use.names = FALSE)), names(df))
  sparse_c <- c(STAGE06B_ORGAN_BLOCKS$Capitulum_Corymb, STAGE06B_ORGAN_BLOCKS$Vegetative_Habit, STAGE06B_ORGAN_BLOCKS$Cauline_Ontogeny)
  is_cal <- if ("is_calibrated_mm" %in% names(df)) (!is.na(df$is_calibrated_mm[idx_tr]) & as.logical(df$is_calibrated_mm[idx_tr])) else rep(FALSE, length(idx_tr))
  mm_c <- grep("_(mm|cm)$", all_c, value = TRUE)
  denom <- max(1L, length(idx_tr))
  keep <- character(0)
  for (cl in all_c) {
    v <- suppressWarnings(as.numeric(df[[cl]][idx_tr]))
    if (cl %in% mm_c) v[!is_cal] <- NA_real_
    fin <- v[is.finite(v)]
    min_cov <- if (cl %in% sparse_c) 0.25 else 0.50
    if (length(fin) >= 10L && (length(fin) / denom) >= min_cov && isTRUE(stats::sd(fin) > 1e-6)) {
      keep <- c(keep, cl)
    }
  }
  max_p <- max(3L, min(22L, floor(length(idx_tr) / 3L)))
  if (length(keep) > max_p) {
    # Prioritize balanced representation across organ blocks ranked by variance coverage
    cov_r <- vapply(keep, function(cl) mean(is.finite(suppressWarnings(as.numeric(df[[cl]][idx_tr])))), numeric(1L))
    keep <- keep[order(-cov_r)][seq_len(max_p)]
  }
  keep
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

.test_sympatric_bimodality_r <- function(scores_sym) {
  s <- scores_sym[is.finite(scores_sym)]
  if (length(s) < 14L || !isTRUE(stats::sd(s) >= 1e-4)) {
    return(list(bimodal_isolated = FALSE, delta_bic = NA_real_, intermed_frac = NA_real_))
  }
  probs_sym <- 1.0 / (1.0 + exp(-pmax(-20.0, pmin(20.0, s))))
  intermed_f <- mean(probs_sym > 0.30 & probs_sym < 0.70)
  delta_bic <- NA_real_
  ashman_d <- 0.0
  if (requireNamespace("mclust", quietly = TRUE)) {
    mc1 <- tryCatch(mclust::Mclust(s, G = 1L, verbose = FALSE), error = function(e) NULL)
    mc2 <- tryCatch(mclust::Mclust(s, G = 2L, modelNames = "E", verbose = FALSE), error = function(e) NULL)
    if (!is.null(mc1) && !is.null(mc2) && is.finite(mc1$bic) && is.finite(mc2$bic)) {
      delta_bic <- as.numeric(mc2$bic - mc1$bic)
      mus <- as.numeric(mc2$parameters$mean)
      sd_pool <- sqrt(as.numeric(mc2$parameters$variance$sigmasq[1L]))
      if (length(mus) == 2L && is.finite(sd_pool) && sd_pool > 1e-5) {
        ashman_d <- abs(mus[2L] - mus[1L]) / sd_pool
      }
    }
  }
  bimod_ok <- is.finite(delta_bic) && (delta_bic >= 6.0) && (ashman_d >= 2.0) && (intermed_f <= 0.18)
  list(bimodal_isolated = bimod_ok, delta_bic = round(delta_bic, 2), intermed_frac = round(intermed_f, 4))
}

evaluate_single_historical_concept_r <- function(df, concept_row, pu_part, focal_taxon, seed = 42L) {
  cid <- as.character(concept_row$concept_id[1L])
  canon <- as.character(concept_row$canonical_concept[1L])
  rec_var <- .nz_infra(concept_row$recommended_packera_var_name[1L])
  if (!nzchar(rec_var)) rec_var <- canon
  nom_act <- .nz_infra(concept_row$nomenclatural_action_needed[1L])
  pub_yr <- suppressWarnings(as.integer(concept_row$publication_year[1L]))

  idx_c <- pu_part$idx_cand; idx_s <- pu_part$idx_ss; idx_u <- pu_part$idx_usym
  nc <- length(idx_c); ns <- length(idx_s)

  base_out <- function(verdict_lbl, cand_sp_pend = FALSE, oof_c = NA_real_, oof_s = NA_real_,
                       rep_min = NA_real_, dm = NA_real_, pu_d = NA_real_, n_iqr = 0L, top_tr = "",
                       de = NA_real_, dc = NA_real_, eq_q = NA_real_, eco_pur = NA_real_, gap_k = NA_real_,
                       ddoy = NA_real_, ph_q = NA_real_, cyto_b = FALSE, gdi_m = NA_real_, sym_bi = FALSE) {
    data.frame(
      concept_id = cid, parent_species = focal_taxon, canonical_concept = canon,
      recommended_packera_var_name = rec_var, nomenclatural_action_needed = nom_act,
      publication_year = pub_yr, anchor_mode = pu_part$anchor_mode,
      physical_only_status = pu_part$physical_only_status,
      n_physical_sheets = pu_part$n_phys_sheets, n_physical_otus = pu_part$n_phys_otus,
      n_topotype_otus = pu_part$n_topo_otus, n_cand_anchors = nc, n_ss_anchors = ns,
      n_sympatric_unlabeled = length(idx_u), n_type_vouchers = length(pu_part$cand_type_cats),
      cand_oof_recall = round(oof_c, 4), ss_oof_recall = round(oof_s, 4),
      min_group_oof_recall = round(min(oof_c, oof_s), 4),
      fertile_min_oof_recall = round(rep_min, 4), mahalanobis_d = round(dm, 3),
      patten_unitt_d75_90 = round(pu_d, 3), n_non_overlapping_iqr_traits = as.integer(n_iqr),
      top_diagnostic_traits = top_tr, d_edaph = round(de, 3), d_clim = round(dc, 3),
      edaphic_perm_q = signif(eq_q, 4), ecoregion_sorting_purity = round(eco_pur, 3),
      min_gap_km = round(gap_k, 1), abs_delta_hopkins_doy = round(ddoy, 1),
      pheno_wilcox_q = signif(ph_q, 4), has_cytotype_barrier = isTRUE(cyto_b),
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
      audit_row = base_out("Data_Deficient_Needs_Types_or_Topotypes"),
      key_df = data.frame(), det_df = data.frame(), plot_data = NULL
    ))
  }

  idx_tr <- c(idx_s, idx_c)
  y_tr <- c(rep(0L, ns), rep(1L, nc))
  w_tr <- c(pu_part$w_ss, pu_part$w_cand)
  feat_cols <- select_stage06b_multiorgan_features(df, idx_tr)
  if (length(feat_cols) < 2L) {
    return(list(
      audit_row = base_out("Data_Deficient_Needs_Types_or_Topotypes"),
      key_df = data.frame(), det_df = data.frame(), plot_data = NULL
    ))
  }

  # Gathering + spatial-deme blocked 5-fold CV
  eks_v <- if ("exsiccatae_key" %in% names(df)) .nz_infra(df$exsiccatae_key[idx_tr]) else rep("", length(idx_tr))
  lat_tr <- if ("decimalLatitude" %in% names(df)) suppressWarnings(as.numeric(df$decimalLatitude[idx_tr])) else rep(NA_real_, length(idx_tr))
  lon_tr <- if ("decimalLongitude" %in% names(df)) suppressWarnings(as.numeric(df$decimalLongitude[idx_tr])) else rep(NA_real_, length(idx_tr))
  cat_tr <- .nz_infra(df$catalogNumber[idx_tr])
  blk_tr <- ifelse(
    is.finite(lat_tr) & is.finite(lon_tr),
    paste0("G_", round(lat_tr / 0.25), "_", round(lon_tr / 0.25)),
    ifelse(nzchar(eks_v), paste0("E_", eks_v), paste0("C_", cat_tr))
  )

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
  mm_f <- grep("_(mm|cm)$", feat_cols, value = TRUE)
  X_all <- as.matrix(sapply(feat_cols, function(cl) {
    vv <- suppressWarnings(as.numeric(df[[cl]]))
    if (cl %in% mm_f) vv[!is_cal_all] <- NA_real_
    vv
  }))
  if (is.null(dim(X_all))) X_all <- matrix(X_all, nrow = nrow(df))
  colnames(X_all) <- feat_cols

  X_tr <- X_all[idx_tr, , drop = FALSE]
  oof_prob <- rep(NA_real_, length(idx_tr)); oof_sc <- rep(NA_real_, length(idx_tr)); oof_d2 <- rep(NA_real_, length(idx_tr))
  for (f in sort(unique(fold_id))) {
    te <- which(fold_id == f); tr <- which(fold_id != f)
    if (sum(y_tr[tr] == 0L) < 3L || sum(y_tr[tr] == 1L) < 3L) next
    mf <- .fit_weighted_binary_cda_boost(X_tr[tr, , drop = FALSE], y_tr[tr], w_tr[tr])
    pf <- .predict_weighted_binary_cda_boost(mf, X_tr[te, , drop = FALSE])
    oof_prob[te] <- pf$prob_cand; oof_sc[te] <- pf$score
    oof_d2[te] <- ifelse(y_tr[te] == 1L, pf$d2_cand, pf$d2_ss)
  }

  cand_rec <- mean(oof_prob[y_tr == 1L] >= 0.50, na.rm = TRUE)
  ss_rec <- mean(oof_prob[y_tr == 0L] < 0.50, na.rm = TRUE)
  min_rec <- min(cand_rec, ss_rec)

  cap_tr <- if ("log1p_capitulum_count" %in% names(df)) suppressWarnings(as.numeric(df$log1p_capitulum_count[idx_tr])) else rep(NA_real_, length(idx_tr))
  fert_m <- is.finite(cap_tr) & (cap_tr > 0.0) & is.finite(oof_prob)
  fert_min <- if (sum(fert_m & y_tr == 1L) >= 5L && sum(fert_m & y_tr == 0L) >= 5L) {
    min(mean(oof_prob[fert_m & y_tr == 1L] >= 0.50), mean(oof_prob[fert_m & y_tr == 0L] < 0.50))
  } else NA_real_

  mdl_full <- .fit_weighted_binary_cda_boost(X_tr, y_tr, w_tr)
  pr_all <- .predict_weighted_binary_cda_boost(mdl_full, X_all)
  d2_bc <- max(0.0, mdl_full$d2_raw - ncol(X_tr) * (1.0 / max(2L, ns) + 1.0 / max(2L, nc)))
  d_mah <- sqrt(d2_bc)

  s0 <- oof_sc[y_tr == 0L & is.finite(oof_sc)]; s1 <- oof_sc[y_tr == 1L & is.finite(oof_sc)]
  pu_d <- if (length(s0) >= 5L && length(s1) >= 5L) {
    if (isTRUE(mean(s1) < mean(s0))) { tmp <- s1; s1 <- -s0; s0 <- -tmp }
    (mean(s1) - stats::qt(0.75, df = max(2L, length(s1) - 1L)) * stats::sd(s1)) -
      (mean(s0) + stats::qt(0.90, df = max(2L, length(s0) - 1L)) * stats::sd(s0))
  } else NA_real_

  # Key traits & IQR non-overlap
  lin_lbl <- rep(NA_character_, nrow(df))
  lin_lbl[idx_s] <- paste0(focal_taxon, " (s.s.)")
  lin_lbl[idx_c] <- rec_var
  key_sub <- if (exists("build_dichotomous_key_table", mode = "function")) build_dichotomous_key_table(df, lin_lbl) else data.frame()
  if (nrow(key_sub) > 0L) key_sub$concept_id <- cid
  n_iqr <- if (nrow(key_sub) > 0L && "has_non_overlapping_iqr" %in% names(key_sub)) sum(key_sub$has_non_overlapping_iqr %in% TRUE) else 0L
  top_tr <- if (nrow(key_sub) > 0L) paste(utils::head(key_sub$trait_name, 3L), collapse = ";") else ""

  # Ecological, biogeographic, phenological, cytological, & genomic streams
  pw_seed <- data.frame(lineage_a = paste0(focal_taxon, " (s.s.)"), lineage_b = rec_var, stringsAsFactors = FALSE)
  pw_eco <- if (exists("augment_pairwise_niche_and_pheno", mode = "function")) augment_pairwise_niche_and_pheno(df, lin_lbl, pw_seed) else pw_seed
  de <- if ("d_edaph" %in% names(pw_eco)) as.numeric(pw_eco$d_edaph[1L]) else NA_real_
  dc <- if ("d_clim" %in% names(pw_eco)) as.numeric(pw_eco$d_clim[1L]) else NA_real_
  gap_k <- if ("min_interlineage_gap_km" %in% names(pw_eco)) as.numeric(pw_eco$min_interlineage_gap_km[1L]) else NA_real_
  ddoy <- if ("delta_hopkins_doy_days" %in% names(pw_eco)) as.numeric(pw_eco$delta_hopkins_doy_days[1L]) else NA_real_

  ed_cols <- intersect(c("lithic_outcrop_index", "soil_ca_mg_molar_ratio", "fine_soil_ph", "fine_soil_sand", "wetland_seepage_index", "fine_bedrock_depth_cm"), names(df))
  ed_ps <- vapply(ed_cols, function(cl) {
    va <- suppressWarnings(as.numeric(df[[cl]][idx_s])); vb <- suppressWarnings(as.numeric(df[[cl]][idx_c]))
    va <- va[is.finite(va)]; vb <- vb[is.finite(vb)]
    if (length(va) < 5L || length(vb) < 5L) return(NA_real_)
    tryCatch(stats::wilcox.test(va, vb)$p.value, error = function(e) NA_real_)
  }, numeric(1L))
  eq_q <- if (any(is.finite(ed_ps))) min(stats::p.adjust(ed_ps[is.finite(ed_ps)], method = "BH")) else NA_real_

  hop_v <- if ("hopkins_adjusted_doy" %in% names(df)) suppressWarnings(as.numeric(df$hopkins_adjusted_doy)) else rep(NA_real_, nrow(df))
  ph_q <- if (sum(is.finite(hop_v[idx_s])) >= 5L && sum(is.finite(hop_v[idx_c])) >= 5L) {
    tryCatch(stats::wilcox.test(hop_v[idx_s], hop_v[idx_c])$p.value, error = function(e) NA_real_)
  } else NA_real_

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

  # Sympatric bimodality on sympatric anchors + held-out U_sym
  sym_idx <- unique(c(idx_c, idx_u))
  sym_test <- .test_sympatric_bimodality_r(pr_all$score[sym_idx])

  # Locked Four-Tier Decision Rules (Decisions 5 & 9)
  pass_85 <- is.finite(min_rec) && (min_rec >= 0.85) && (n_iqr >= 1L)
  pass_75 <- (is.finite(min_rec) && (min_rec >= 0.75)) ||
    (is.finite(fert_min) && (fert_min >= 0.78)) ||
    (is.finite(pu_d) && (pu_d >= 0.0))
  has_repro_iso <- (is.finite(gdi_m) && gdi_m >= 0.70) || isTRUE(cyto_b) || isTRUE(sym_test$bimodal_isolated)
  has_eco_geo <- (is.finite(de) && de < 0.50) || (is.finite(eq_q) && eq_q < 0.05) ||
    (is.finite(eco_pur) && eco_pur >= 0.70) || (is.finite(gap_k) && gap_k >= 100.0) ||
    (is.finite(ddoy) && ddoy >= 14.0 && is.finite(ph_q) && ph_q < 0.05)

  verdict <- if (pass_85 && has_repro_iso && pu_part$anchor_mode == "Physical_Types_and_Slips") {
    "Resurrect_as_Distinct_Species"
  } else if (pass_75 && has_eco_geo) {
    "Recognize_Valid_Variety"
  } else {
    "Retain_in_Synonymy"
  }
  cand_sp_pend <- (verdict == "Recognize_Valid_Variety") && pass_85 && !is.finite(gdi_m)

  # Mondrian conformal inlier & curatorial determination ledger (posterior >= 0.90, no Tier-A mutation)
  q90_d2_cand <- stats::quantile(oof_d2[y_tr == 1L & is.finite(oof_d2)], probs = 0.90, na.rm = TRUE, names = FALSE)
  if (!is.finite(q90_d2_cand)) q90_d2_cand <- stats::qchisq(0.90, df = ncol(X_tr))
  det_df <- data.frame()
  if (verdict %in% c("Resurrect_as_Distinct_Species", "Recognize_Valid_Variety") && length(idx_u) > 0L) {
    hit_u <- idx_u[is.finite(pr_all$prob_cand[idx_u]) & (pr_all$prob_cand[idx_u] >= 0.90) & (pr_all$d2_cand[idx_u] <= q90_d2_cand)]
    if (length(hit_u) > 0L) {
      det_df <- data.frame(
        catalogNumber = .nz_infra(df$catalogNumber[hit_u]),
        plant_individual_id = if ("plant_individual_id" %in% names(df)) df$plant_individual_id[hit_u] else 0L,
        institutionCode = if ("institutionCode" %in% names(df)) .nz_infra(df$institutionCode[hit_u]) else "",
        parent_species = focal_taxon,
        recommended_infraspecific_taxon = if (verdict == "Resurrect_as_Distinct_Species") as.character(concept_row$basionym_name[1L]) else rec_var,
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
      rep_min = fert_min, dm = d_mah, pu_d = pu_d, n_iqr = n_iqr, top_tr = top_tr,
      de = de, dc = dc, eq_q = eq_q, eco_pur = eco_pur, gap_k = gap_k,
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
