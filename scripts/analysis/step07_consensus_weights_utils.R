if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)

if (!exists(".resolve_step07_anchor_mask", envir = environment(), mode = "function")) {
  if (exists("packera_source_once", mode = "function")) {
    packera_source_once("scripts/analysis/step07_hopkins_consensus_utils.R", ".resolve_step07_anchor_mask", local_env = environment())
  } else {
    .hc_dirs <- dirname(c(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)),
                          unlist(lapply(sys.frames(), function(fr) fr$ofile))))
    .hc_dirs <- .hc_dirs[!is.na(.hc_dirs) & nzchar(.hc_dirs)]
    for (.hc_p in unique(c("scripts/analysis/step07_hopkins_consensus_utils.R", file.path(.hc_dirs, "step07_hopkins_consensus_utils.R")))) {
      if (!is.na(.hc_p) && nzchar(.hc_p) && file.exists(.hc_p)) { source(.hc_p, local = environment()); break }
    }
  }
}

compute_cohens_kappa <- function(y_true, y_pred, default_kappa = 0.70) {
  if (exists("compute_cohens_kappa_core", mode = "function")) {
    valid <- !is.na(y_true) & !is.na(y_pred) & nzchar(as.character(y_true)) & nzchar(as.character(y_pred))
    if (sum(valid) < 4L) return(max(0.05, default_kappa))
    yt <- as.character(y_true[valid]); yp <- as.character(y_pred[valid])
    if (length(sort(unique(c(yt, yp)))) < 2L || length(unique(yt)) < 2L) return(max(0.05, min(0.95, mean(yt == yp))))
    return(compute_cohens_kappa_core(yt, yp, min_n = 4L, drop_unknown = FALSE, clamp = c(0.05, 0.99), default_val = max(0.05, default_kappa), digits = 4L))
  }
  valid <- !is.na(y_true) & !is.na(y_pred) & nzchar(as.character(y_true)) & nzchar(as.character(y_pred))
  if (sum(valid) < 4L) return(max(0.05, default_kappa))
  yt <- as.character(y_true[valid]); yp <- as.character(y_pred[valid]); lvls <- sort(unique(c(yt, yp)))
  if (length(lvls) < 2L || length(unique(yt)) < 2L) return(max(0.05, min(0.95, mean(yt == yp))))
  tab <- table(factor(yt, levels = lvls), factor(yp, levels = lvls)); n_tot <- sum(tab)
  p_o <- sum(diag(tab)) / n_tot; p_e <- sum((rowSums(tab) / n_tot) * (colSums(tab) / n_tot))
  if (!is.finite(p_e) || (1.0 - p_e) <= 1e-8) return(max(0.05, p_o))
  kv <- (p_o - p_e) / (1.0 - p_e); if (!is.finite(kv)) return(max(0.05, default_kappa))
  max(0.05, min(0.99, round(kv, 4)))
}

.compute_oof_class_precision_map <- function(y_true_vec, y_pred_vec, prior_alpha = 0.5) {
  ok <- !is.na(y_true_vec) & !is.na(y_pred_vec) & nzchar(y_true_vec) & nzchar(y_pred_vec) & (y_true_vec != "Unknown") & (y_pred_vec != "Unknown")
  if (sum(ok) < 6L) return(numeric(0))
  yt <- as.character(y_true_vec[ok]); yp <- as.character(y_pred_vec[ok]); true_taxa <- sort(unique(yt)); all_taxa <- sort(unique(c(true_taxa, yp)))
  if (length(true_taxa) < 2L || length(all_taxa) < 2L) return(numeric(0))
  K_cols <- length(all_taxa); C_mat <- matrix(0.0, nrow = length(true_taxa), ncol = K_cols, dimnames = list(true_taxa, all_taxa))
  for (k_tx in true_taxa) { idx_k <- which(yt == k_tx); n_k <- length(idx_k); for (j_tx in all_taxa) C_mat[k_tx, j_tx] <- (sum(yp[idx_k] == j_tx) + prior_alpha / K_cols) / (n_k + prior_alpha) }
  prec_out <- stats::setNames(rep(1.0, K_cols), all_taxa)
  for (j_tx in all_taxa) {
    cs <- sum(C_mat[, j_tx]); dv <- if (j_tx %in% rownames(C_mat)) C_mat[j_tx, j_tx] else (prior_alpha / K_cols)
    prec_out[[j_tx]] <- min(1.0, max(0.05, round(if (is.finite(cs) && cs > 1e-12) dv / cs else 1.0, 4)))
  }
  prec_out
}

.resolve_step07_anthesis_flag <- function(df, n = nrow(df)) {
  if ("is_active_anthesis" %in% names(df)) { v <- as.logical(df$is_active_anthesis); v[is.na(v)] <- TRUE; v } else resolve_active_anthesis_mask(df)
}

compute_modality_reliability_weights <- function(df) {
  n <- nrow(df); if (n == 0L) return(c(morph = 0.80, edaphic = 0.65, pheno = 0.55))
  sub_a <- df[.resolve_step07_anchor_mask(df), , drop = FALSE]; na_s <- nrow(sub_a); y_true <- as.character(sub_a$species_standardized)
  n_true_taxa <- length(unique(y_true[!is.na(y_true) & nzchar(y_true) & y_true != "Unknown"]))
  m_pure <- if ("morph_tier_source" %in% names(sub_a)) (is.na(sub_a$morph_tier_source) | sub_a$morph_tier_source == "Basal_Rosette") else rep(TRUE, na_s)
  y_morph <- .chr_col(sub_a, "cda_predicted_taxon", na_s)
  def_morph <- if ("loocv_accuracy" %in% names(df) && any(is.finite(as.numeric(df$loocv_accuracy)))) stats::median(as.numeric(df$loocv_accuracy), na.rm = TRUE) else 0.80
  y_edaph <- if ("edaphic_best_fit_taxon" %in% names(sub_a)) as.character(sub_a$edaphic_best_fit_taxon) else .chr_col(sub_a, "rf_predicted_taxon", na_s)
  cv_med <- if ("spatial_block_cv_acc" %in% names(df) && any(is.finite(suppressWarnings(as.numeric(df$spatial_block_cv_acc))))) stats::median(suppressWarnings(as.numeric(df$spatial_block_cv_acc)), na.rm = TRUE) else 0.65
  if (n_true_taxa < 2L) {
    out_m_a <- if ("morphometric_outlier_flag" %in% names(sub_a)) as.logical(sub_a$morphometric_outlier_flag[m_pure]) else rep(FALSE, sum(m_pure)); out_m_a[is.na(out_m_a)] <- FALSE
    w_morph <- round(min(0.80, max(0.30, (if (length(out_m_a) > 0L) mean(!out_m_a) else 0.80) * 0.65)), 4)
    eco_reg_a <- if ("ecotype_regime" %in% names(sub_a)) as.character(sub_a$ecotype_regime) else .chr_col(sub_a, "analysis_group", na_s)
    rf_reg_a <- if ("rf_predicted_taxon" %in% names(sub_a)) as.character(sub_a$rf_predicted_taxon) else .chr_col(sub_a, "edaphic_best_fit_taxon", na_s)
    u_eco_reg <- unique(eco_reg_a[!is.na(eco_reg_a) & nzchar(eco_reg_a) & eco_reg_a != "Unknown"])
    w_edaph <- if (length(u_eco_reg) >= 2L && any(rf_reg_a %in% u_eco_reg, na.rm = TRUE)) max(0.15, min(0.85, compute_cohens_kappa(eco_reg_a, rf_reg_a, default_kappa = 0.50))) else round(min(0.75, max(0.20, 2.0 * (cv_med - 0.50))), 4)
  } else {
    w_morph <- max(0.05, compute_cohens_kappa(y_true[m_pure], y_morph[m_pure], default_kappa = def_morph))
    w_edaph <- max(0.05, compute_cohens_kappa(y_true, y_edaph, default_kappa = cv_med))
  }
  anth_a <- .resolve_step07_anthesis_flag(sub_a, na_s); hop_col_a <- intersect(c("hopkins_adjusted_doy", "doy"), names(sub_a))[1L]
  doy_a <- if (!is.na(hop_col_a)) .num_col(sub_a, hop_col_a, na_s) else rep(NA_real_, na_s)
  ddoy_a <- .coalesce_step07_ddoy_resid(sub_a, na_s)
  ok_ph_cls <- which(anth_a & is.finite(doy_a) & doy_a >= 1.0 & doy_a <= 366.0 & !is.na(y_true) & nzchar(y_true) & y_true != "Unknown")
  tx_ph_valid <- if (length(ok_ph_cls) >= 4L) names(which(table(y_true[ok_ph_cls]) >= 2L)) else character(0)
  ok_ph_cls <- ok_ph_cls[y_true[ok_ph_cls] %in% tx_ph_valid]
  w_pheno <- if (length(tx_ph_valid) >= 2L && length(ok_ph_cls) >= 4L) {
    th_ph <- 2.0 * pi * (doy_a[ok_ph_cls] / 365.25); yt_ph <- y_true[ok_ph_cls]
    m_p <- length(th_ph); gf <- factor(yt_ph, levels = tx_ph_valid); ng <- length(tx_ph_valid)
    sv <- sin(th_ph); cv <- cos(th_ph); stot <- as.numeric(rowsum(sv, gf, reorder = FALSE)); ctot <- as.numeric(rowsum(cv, gf, reorder = FALSE))
    ntot <- as.numeric(tabulate(gf, nbins = ng)); g_idx <- as.integer(gf)
    SM <- matrix(rep(stot, each = m_p), nrow = m_p, ncol = ng); CM <- matrix(rep(ctot, each = m_p), nrow = m_p, ncol = ng)
    NM <- matrix(rep(ntot, each = m_p), nrow = m_p, ncol = ng); ok_loo <- ntot[g_idx] > 1.0
    if (any(ok_loo)) { li <- cbind(which(ok_loo), g_idx[ok_loo]); SM[li] <- SM[li] - sv[ok_loo]; CM[li] <- CM[li] - cv[ok_loo]; NM[li] <- NM[li] - 1.0 }
    MS <- SM / NM; MC <- CM / NM; MU <- atan2(MS, MC); RK <- pmax(pmin(sqrt(MS^2 + MC^2), 0.9995), 1e-4)
    DF_TH <- sweep(-MU, 1L, th_ph, "+")
    DZ <- abs(atan2(sin(DF_TH), cos(DF_TH))) / pmax(sqrt(-2.0 * log(RK)), 2.0 * pi * (6.0 / 365.25))
    yp_ph <- tx_ph_valid[max.col(-DZ, ties.method = "first")]
    max(0.05, min(0.95, compute_cohens_kappa(yt_ph, yp_ph, default_kappa = 0.15)))
  } else if (sum(is.finite(ddoy_a)) >= 4L) 0.20 else 0.15
  w_geno <- if (exists("compute_genomic_kappa_weight", mode = "function")) compute_genomic_kappa_weight(df) else NA_real_
  if (is.finite(w_geno)) c(morph = w_morph, edaphic = w_edaph, pheno = w_pheno, geno = w_geno) else c(morph = w_morph, edaphic = w_edaph, pheno = w_pheno)
}

compute_probabilistic_consensus_scores <- function(df) {
  n <- nrow(df); if (n == 0L) return(df)
  prop_sum_attr <- attr(df, "genomic_propagation_summary"); w_vec <- compute_modality_reliability_weights(df)
  df$w_morph_kappa <- w_vec[["morph"]]; df$w_edaphic_kappa <- w_vec[["edaphic"]]; df$w_pheno_kappa <- w_vec[["pheno"]]
  has_geno_row <- .has_step07_geno_row_mask(df); w_geno_base <- if ("geno" %in% names(w_vec) && is.finite(w_vec[["geno"]])) w_vec[["geno"]] else NA_real_
  sub_a <- df[.resolve_step07_anchor_mask(df), , drop = FALSE]
  y_true_a <- .chr_col(sub_a, "species_standardized", nrow(sub_a))
  m_pure_a <- if ("morph_tier_source" %in% names(sub_a)) (is.na(sub_a$morph_tier_source) | sub_a$morph_tier_source == "Basal_Rosette") else rep(TRUE, nrow(sub_a))
  y_morph_a <- .chr_col(sub_a, "cda_predicted_taxon", nrow(sub_a))
  y_edaph_a <- if ("edaphic_best_fit_taxon" %in% names(sub_a)) as.character(sub_a$edaphic_best_fit_taxon) else .chr_col(sub_a, "rf_predicted_taxon", nrow(sub_a))
  prec_morph <- .compute_oof_class_precision_map(y_true_a[m_pure_a], y_morph_a[m_pure_a]); prec_edaph <- .compute_oof_class_precision_map(y_true_a, y_edaph_a)
  vec_prec <- function(pmap, tx_v) {
    out <- rep(1.0, length(tx_v))
    if (length(pmap) > 0L) { m <- match(tx_v, names(pmap)); ok <- !is.na(m) & !is.na(tx_v) & nzchar(tx_v); out[ok] <- as.numeric(pmap[m[ok]]) }
    out
  }
  df_nms_c <- names(df); given_sp_cv <- as.character(df$species_standardized)
  morph_sp_cv <- .chr_col(df, "cda_predicted_taxon", n); morph_sp_cv[!is.na(morph_sp_cv) & !nzchar(morph_sp_cv)] <- NA_character_
  cda_p_cv <- .num_col(df, "cda_posterior_prob", n); is_mo_cv <- .lgl_col(df, "morphometric_outlier_flag", n); has_geo_cv <- is.finite(.num_col(df, "decimalLatitude", n))
  edaph_sp_cv <- if ("edaphic_best_fit_taxon" %in% df_nms_c) as.character(df$edaphic_best_fit_taxon) else .chr_col(df, "rf_predicted_taxon", n)
  edaph_sp_cv[!is.na(edaph_sp_cv) & !nzchar(edaph_sp_cv)] <- NA_character_
  rf_p_cv <- .num_col(df, "rf_predicted_prob", n); rf_g_cv <- .num_col(df, "rf_given_taxon_prob", n)
  ez_cv <- .num_col(df, "edaphic_z_score", n); tez_cv <- .num_col(df, "type_edaphic_z_score", n); ddoy_r_cv <- .coalesce_step07_ddoy_resid(df, n)
  ded_cv <- if ("edaphic_niche_overlap_d" %in% df_nms_c) .num_col(df, "edaphic_niche_overlap_d", n) else .num_col(df, "edaphic_schoener_d", n)
  is_anth_cv <- if ("is_active_anthesis" %in% df_nms_c) .lgl_col(df, "is_active_anthesis", n) else rep(TRUE, n)
  w_morph_base <- w_vec[["morph"]]; w_edaph_base <- w_vec[["edaphic"]]; w_pheno_base <- w_vec[["pheno"]]
  is_single_sp_cons <- length(unique(given_sp_cv[!is.na(given_sp_cv) & nzchar(given_sp_cv) & given_sp_cv != "Unknown"])) < 2L
  eco_reg_cv <- if ("ecotype_regime" %in% df_nms_c) as.character(df$ecotype_regime) else .chr_col(df, "analysis_group", n)
  sd2_cv <- .num_col(df, "self_morph_mahal_d2", n); sdf_cv <- .num_col(df, "self_morph_df", n, 6.0); sdf_cv[!is.finite(sdf_cv) | sdf_cv < 1.0] <- 6.0
  geno_sp_cv <- .chr_col(df, "geno_predicted_taxon", n); geno_p_cv <- .num_col(df, "geno_posterior_prob", n); geno_qmax_cv <- .num_col(df, "q_max", n); deme_w_cv <- .num_col(df, "geno_deme_weight_scale", n)
  geno_tier_cv <- if ("geno_linkage_tier" %in% df_nms_c) as.character(df$geno_linkage_tier) else .chr_col(df, "linkage_tier", n)
  geno_adm_cv <- if ("is_geno_admixed" %in% df_nms_c) .step07_safe_bool(df$is_geno_admixed) else rep(FALSE, n)
  geno_qry_cv <- if ("is_putative_novel_or_hybrid_query" %in% df_nms_c) .step07_safe_bool(df$is_putative_novel_or_hybrid_query) else rep(FALSE, n)
  geno_link_scale <- ifelse(geno_tier_cv == "G1_Direct_Voucher", 1.00, ifelse(geno_tier_cv == "G1_Exsiccatae_Isoduplicate", 0.95,
                     ifelse(geno_tier_cv == "G2_Population_Voucher_Proxy", 0.90, ifelse(geno_tier_cv == "G2_Conditional_Deme_Hull", ifelse(is.finite(deme_w_cv) & deme_w_cv > 0.0, pmin(0.75, pmax(0.45, deme_w_cv)), 0.75), 0.00))))
  geno_link_scale[is.na(geno_link_scale)] <- 0.0; run_has_geno <- any(has_geno_row) && is.finite(w_geno_base)
  df$w_geno_kappa <- if (run_has_geno) ifelse(has_geno_row, round(w_geno_base * geno_link_scale, 4), 0.0) else NA_real_
  t0_abstain_cv <- if ("tier0_abstention_flag" %in% df_nms_c) suppressWarnings(as.integer(df$tier0_abstention_flag)) else rep(NA_integer_, n)
  t0_cal_tax_cv <- trimws(.chr_col(df, "tier0_calibrated_taxon", n)); t0_cal_prob_cv <- .num_col(df, "tier0_calibrated_prob", n)
  lopo_raw <- if (!is.null(prop_sum_attr) && !is.null(prop_sum_attr$lopo_cv_kappa)) suppressWarnings(as.numeric(prop_sum_attr$lopo_cv_kappa)) else NA_real_
  lopo_cv_kappa <- min(1.0, max(0.0, if (is.finite(lopo_raw)) lopo_raw else 0.60))
  known_species_pool <- unique(given_sp_cv[!is.na(given_sp_cv) & nzchar(trimws(given_sp_cv)) & given_sp_cv != "Unknown"])

  morph_is_sub <- !is.na(morph_sp_cv) & grepl("^Morphotype_K", morph_sp_cv); m_sub <- rep(is_single_sp_cons, n) | morph_is_sub
  edaph_is_eco <- !is.na(edaph_sp_cv) & grepl("^Ecotype_", edaph_sp_cv); e_sub <- rep(is_single_sp_cons, n) | edaph_is_eco
  p_m <- rep(NA_real_, n); has_gmm_c <- "gmm_cluster" %in% df_nms_c
  if (any(m_sub)) {
    is_s <- which(m_sub); pm_s <- ifelse(!is.na(morph_sp_cv[is_s]) | has_gmm_c, 0.08, NA_real_); fs <- is.finite(sd2_cv[is_s])
    if (any(fs)) pm_s[fs] <- pmin(0.85, pmax(0.05, stats::pchisq(sd2_cv[is_s[fs]], df = sdf_cv[is_s[fs]]) * 0.45))
    pm_s[is_mo_cv[is_s]] <- 0.72; p_m[is_s] <- pm_s
  }
  if (any(m_nsp <- !m_sub & !is.na(morph_sp_cv))) {
    in_s <- which(m_nsp); dsp <- !is.na(given_sp_cv[in_s]) & (morph_sp_cv[in_s] != given_sp_cv[in_s])
    p_m[in_s] <- ifelse(dsp, pmax(ifelse(is.finite(cda_p_cv[in_s]), cda_p_cv[in_s], 0.75), ifelse(is_mo_cv[in_s], 0.80, 0.55)),
                        ifelse(is_mo_cv[in_s], 0.65, ifelse(is.finite(cda_p_cv[in_s]), pmax(0.0, 1.0 - cda_p_cv[in_s]), 0.10)))
  }
  p_e <- rep(NA_real_, n); z_u_all <- ifelse(is.finite(ez_cv), ez_cv, tez_cv); has_z_geo <- has_geo_cv & is.finite(z_u_all)
  if (any(e_sub)) {
    ie <- which(e_sub); pe_s <- rep(NA_real_, length(ie)); ec_ok <- edaph_is_eco[ie] & !is.na(eco_reg_cv[ie]) & nzchar(eco_reg_cv[ie])
    if (any(ec_ok)) pe_s[ec_ok] <- ifelse(edaph_sp_cv[ie[ec_ok]] == eco_reg_cv[ie[ec_ok]], 0.08, 0.35)
    zg <- has_z_geo[ie]; if (any(zg)) pe_s[zg] <- pmin(0.92, pmax(0.04, stats::pchisq(z_u_all[ie[zg]]^2, df = 1) * 0.55)); p_e[ie] <- pe_s
  }
  if (any(e_nsp <- !e_sub & !is.na(edaph_sp_cv))) {
    ine <- which(e_nsp); dse <- !is.na(given_sp_cv[ine]) & (edaph_sp_cv[ine] != given_sp_cv[ine])
    p_e[ine] <- ifelse(dse, ifelse(is.finite(rf_p_cv[ine]), pmax(0.55, pmin(0.98, rf_p_cv[ine])), ifelse(is.finite(ez_cv[ine]) & ez_cv[ine] > 2.0, pmin(0.95, 0.55 + 0.10 * (ez_cv[ine] - 2.0)), ifelse(is.finite(ded_cv[ine]) & ded_cv[ine] < 0.35, 0.80, 0.65))),
                       ifelse(is.finite(rf_g_cv[ine]), pmax(0.05, pmin(0.85, 1.0 - rf_g_cv[ine])), ifelse(is.finite(rf_p_cv[ine]), pmax(0.05, pmin(0.85, 1.0 - rf_p_cv[ine])), ifelse(is.finite(ez_cv[ine]) & ez_cv[ine] > 2.5, pmin(0.75, 0.25 * ez_cv[ine]), 0.10))))
  }
  if (any(e_zonly <- !e_sub & is.na(edaph_sp_cv) & has_z_geo)) p_e[e_zonly] <- pmin(0.95, pmax(0.05, stats::pchisq(z_u_all[e_zonly]^2, df = 1) * 0.85))
  p_p <- ifelse(is_anth_cv & is.finite(ddoy_r_cv), pmin(1.0, abs(ddoy_r_cv) / 30.0), NA_real_)
  p_g <- rep(NA_real_, n)
  if (is.finite(w_geno_base) && any(g_act <- has_geno_row & (geno_link_scale > 0.0))) {
    ig <- which(g_act); g_ad <- geno_adm_cv[ig] | geno_qry_cv[ig]; g_df <- !g_ad & !is.na(geno_sp_cv[ig]) & !is.na(given_sp_cv[ig]) & (geno_sp_cv[ig] != given_sp_cv[ig])
    pg_v <- if (is_single_sp_cons) ifelse(is.finite(geno_qmax_cv[ig]) & geno_qmax_cv[ig] < 0.75, 0.55, 0.08) else ifelse(is.finite(geno_p_cv[ig]), pmax(0.02, pmin(0.65, 1.0 - geno_p_cv[ig])), 0.08)
    if (any(g_df)) pg_v[g_df] <- ifelse(is.finite(geno_p_cv[ig[g_df]]), pmax(0.55, pmin(0.99, geno_p_cv[ig[g_df]])), if (is_single_sp_cons) 0.08 else 0.80)
    if (any(g_ad)) pg_v[g_ad] <- ifelse(is.finite(geno_qmax_cv[ig[g_ad]]), pmax(if (is_single_sp_cons) 0.35 else 0.40, pmin(0.92, 1.0 - geno_qmax_cv[ig[g_ad]])), if (is_single_sp_cons) 0.72 else 0.65)
    p_g[ig] <- pg_v
  }
  has_t0_s <- (geno_link_scale == 0.0) & !is.na(t0_abstain_cv) & (t0_abstain_cv == 0L) & is.finite(t0_cal_prob_cv) & (t0_cal_prob_cv >= 0.80) & !is.na(t0_cal_tax_cv) & nzchar(t0_cal_tax_cv) & (t0_cal_tax_cv != "Sensu_Lato_DNA_Required")
  w_t0_v <- ifelse(has_t0_s & lopo_cv_kappa > 0.0, 0.50 * lopo_cv_kappa, NA_real_)
  is_t0_alt <- (grepl(" ", t0_cal_tax_cv, fixed = TRUE) | (t0_cal_tax_cv %in% known_species_pool)) & !is.na(given_sp_cv) & (t0_cal_tax_cv != given_sp_cv)
  p_t0_v <- ifelse(is.finite(w_t0_v), pmin(1.0, pmax(0.0, 1.0 - ifelse(is_t0_alt, 1.0 - t0_cal_prob_cv, t0_cal_prob_cv))), NA_real_)

  W_mat <- cbind(w_morph_base * (0.5 + 0.5 * vec_prec(prec_morph, morph_sp_cv)), w_edaph_base * (0.5 + 0.5 * vec_prec(prec_edaph, edaph_sp_cv)),
                 rep(w_pheno_base, n), ifelse(has_geno_row & is.finite(w_geno_base), w_geno_base * geno_link_scale, NA_real_), w_t0_v)
  P_mat <- cbind(p_m, p_e, p_p, p_g, p_t0_v); AV <- is.finite(P_mat) & is.finite(W_mat); n_mod_out <- as.integer(rowSums(AV))
  W_use <- ifelse(AV, W_mat, 0.0); P_use <- ifelse(AV, P_mat, 0.0); w_sum <- rowSums(W_use)
  p_conf_out <- round(pmin(1.0, pmax(0.0, ifelse(w_sum > 0.0, rowSums(W_use * P_use) / w_sum, 0.0))), 4); p_score_out <- round(1.0 - p_conf_out, 4)
  AV4 <- AV[, 1:4, drop = FALSE]; W4 <- ifelse(AV4, pmax(0.0, W_mat[, 1:4, drop = FALSE]), 0.0); s4 <- rowSums(W4); S4_sx <- matrix(0.0, nrow = n, ncol = 4L)
  if (any(ok4 <- s4 > 0.0)) {
    i4 <- which(ok4); R4 <- round(W4[i4, , drop = FALSE] / s4[i4], 6L)
    im <- max.col(ifelse(AV4[i4, , drop = FALSE], R4, -Inf), ties.method = "first"); ijm <- cbind(seq_along(i4), im)
    R4[ijm] <- round(R4[ijm] + (1.0 - rowSums(R4)), 6L); S4_sx[i4, ] <- R4
  }
  df$w_morph_simplex <- S4_sx[, 1L]; df$w_edaphic_simplex <- S4_sx[, 2L]; df$w_pheno_simplex <- S4_sx[, 3L]; df$w_geno_simplex <- S4_sx[, 4L]
  df$n_available_modalities <- n_mod_out; df$probabilistic_consensus_conflict <- p_conf_out; df$probabilistic_consensus_score <- p_score_out
  if (!is.null(prop_sum_attr)) attr(df, "genomic_propagation_summary") <- prop_sum_attr; df
}
compute_consensus_scores <- compute_probabilistic_consensus_scores
