if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)

.evaluate_step07_specimen_stages <- function(df, mv, bg_ctx, cl_ctx, org_sig, hybrid_eval_fn, gmm_two_delta_bic = 12.0, is_intra = FALSE) {
  n <- nrow(df); df_nms_d <- names(df); sp_g_all <- ifelse(!is.na(mv$sp_all_vec) & nzchar(mv$sp_all_vec), mv$sp_all_vec, "Unknown")
  cyto_bar_lbl_attr <- attr(df, "cytotype_barrier_labels"); n_known_taxa <- max(1L, length(bg_ctx$active_taxa))
  env_db_path <- env_plantmatics_or_packera("PLANTMATICS_DB_PATH", "PACKERA_DB_PATH")
  ok_tl <- !is.na(mv$is_type_dv) & mv$is_type_dv & !is.na(mv$sp_all_vec) & nzchar(mv$sp_all_vec) & is.finite(bg_ctx$lat_vec_geo) & is.finite(bg_ctx$lon_vec_geo)
  n_type_locs_by_sp <- if (any(ok_tl)) vapply(split(paste(round(bg_ctx$lat_vec_geo[ok_tl], 1), round(bg_ctx$lon_vec_geo[ok_tl], 1), sep = "_"), mv$sp_all_vec[ok_tl]), function(v) length(unique(v)), integer(1)) else integer(0)
  bas_m_all <- ifelse(!is.na(mv$nt_bas_dv) & nzchar(trimws(mv$nt_bas_dv)), trimws(mv$nt_bas_dv), NA_character_)
  bas_n_all <- ifelse(!is.na(mv$nt_niche_bas_dv) & nzchar(trimws(mv$nt_niche_bas_dv)) & is.finite(mv$nt_niche_bas_z_dv) & mv$nt_niche_bas_z_dv <= 2.5, trimws(mv$nt_niche_bas_dv), NA_character_)
  df_bb_only <- df[, intersect("backbone_basionym_name", df_nms_d), drop = FALSE]
  het_m_v <- if (exists(".is_het_bas_cand", mode = "function")) .is_het_bas_cand(bas_m_all, sp_g_all, df, seq_len(n), cl_ctx$het_type_keys) else if (exists(".is_homotypic_sensu_stricto_basionym", mode = "function")) (!is.na(bas_m_all) & !.step07_safe_bool(.is_homotypic_sensu_stricto_basionym(bas_m_all, sp_g_all, df = df_bb_only))) else rep(FALSE, n)
  het_n_v <- if (exists(".is_het_bas_cand", mode = "function")) .is_het_bas_cand(bas_n_all, sp_g_all, df, seq_len(n), cl_ctx$het_type_keys) else if (exists(".is_homotypic_sensu_stricto_basionym", mode = "function")) (!is.na(bas_n_all) & !.step07_safe_bool(.is_homotypic_sensu_stricto_basionym(bas_n_all, sp_g_all, df = df_bb_only))) else rep(FALSE, n)
  homo_typ_v <- rep(NA, n); tp_b_ok <- which(!is.na(mv$typ_bas_dv) & nzchar(trimws(mv$typ_bas_dv)))
  if (length(tp_b_ok) > 0L && exists(".is_homotypic_sensu_stricto_basionym", mode = "function")) {
    homo_typ_v[tp_b_ok] <- .step07_safe_bool(.is_homotypic_sensu_stricto_basionym(trimws(mv$typ_bas_dv[tp_b_ok]), sp_g_all[tp_b_ok], df = df[tp_b_ok, intersect(c("backbone_basionym_name", "concept_synonymy_status"), df_nms_d), drop = FALSE]))
  }
  misid_ctx <- if (exists("build_step07_misid_adjudication_context", mode = "function")) build_step07_misid_adjudication_context(df, mv, bg_ctx, is_intra = is_intra) else list(deme_shield = rep(FALSE, n), dist_to_given_gold_km = rep(NA_real_, n), n_deme_75km = integer(n), n_coll_75km = integer(n), neff_by_tx = numeric(0))

  eval_chunk <- function(idx_vec) {
    nc <- length(idx_vec); status_calls <- character(nc); rec_taxa <- character(nc); triage_prios <- character(nc)
    triage_acts <- character(nc); rationales <- character(nc); treat_broad <- character(nc); treat_sub <- character(nc)
    cryptic_cluster_cohesion_pass <- logical(nc); cryptic_non_clinal_pass <- logical(nc); resurrection_basionym <- rep(NA_character_, nc)
    hyb_cand_pass <- logical(nc); hyb_cand_p1 <- rep(NA_character_, nc); hyb_cand_p2 <- rep(NA_character_, nc)
    hyb_cand_d1_km <- rep(Inf, nc); hyb_cand_d2_km <- rep(Inf, nc); hyb_cand_ddoy <- rep(Inf, nc)
    hyb_cand_t_ab <- rep(NA_real_, nc); hyb_cand_d2_perp <- rep(Inf, nc); is_marginal_ext_v <- logical(nc)
    outside_self_95_v <- logical(nc); tier_auth_ok_v <- logical(nc)
    portal_lag_flag <- mv$portal_lag_flag[idx_vec]; portal_lag_gate <- mv$portal_lag_gate[idx_vec]
    rare_al_v <- if ("rare_taxon_lr_alert" %in% df_nms_d) suppressWarnings(as.integer(df$rare_taxon_lr_alert[idx_vec])) else rep(0L, nc)
    rare_sc_v <- if ("rare_taxon_lr_score" %in% df_nms_d) suppressWarnings(as.numeric(df$rare_taxon_lr_score[idx_vec])) else rep(NA_real_, nc)
    rare_tx_v <- if ("complex_local_taxon" %in% df_nms_d) as.character(df$complex_local_taxon[idx_vec]) else rep(NA_character_, nc)
    set_k <- function(k, st, rc, pr, ac, rt, tb, ts) {
      if (!is.na(rare_al_v[k]) && rare_al_v[k] == 1L && !(st %in% c("Confirmed_Type_Control", "Type_Synonymy_Candidate")) && !is.na(rare_tx_v[k]) && nzchar(rare_tx_v[k])) {
        rt <- paste0(rt, sprintf(" [Rare-Taxon LR Alert: %s (LR=%.1f)]", rare_tx_v[k], ifelse(is.finite(rare_sc_v[k]), rare_sc_v[k], 10.0)))
      }
      status_calls[k] <<- st; rec_taxa[k] <<- rc; triage_prios[k] <<- pr; triage_acts[k] <<- ac; rationales[k] <<- rt; treat_broad[k] <<- tb; treat_sub[k] <<- ts
    }

  for (k in seq_len(nc)) {
    i <- idx_vec[k]; given_sp <- sp_g_all[i]
    raw_sp <- if (!is.na(mv$raw_sp_dv[i])) mv$raw_sp_dv[i] else given_sp
    tier <- if (!is.na(mv$tier_dv[i])) mv$tier_dv[i] else "Tier_3_Bronze"; det_t <- tier
    has_obs_doy_i <- mv$valid_doy_all[i]
    sp_med_doy <- if (given_sp %in% names(mv$med_doy)) mv$med_doy[[given_sp]] else mv$glob_circ$med_doy
    sp_q75_doy <- if (given_sp %in% names(mv$q75_doy)) mv$q75_doy[[given_sp]] else mv$glob_circ$q75_doy
    sp_mu_theta <- if (given_sp %in% names(mv$mu_theta_hop)) mv$mu_theta_hop[[given_sp]] else mv$glob_circ$mu_theta
    sp_q75_arc <- if (given_sp %in% names(mv$q75_arc_hop)) mv$q75_arc_hop[[given_sp]] else mv$glob_circ$q75_arc
    hop_doy_i <- if (has_obs_doy_i && is.finite(mv$hop_doy_all[i])) mv$hop_doy_all[i] else sp_med_doy; doy <- hop_doy_i
    hop_arc_i <- if (has_obs_doy_i && is.finite(mv$hop_doy_all[i])) { th_i <- 2.0 * pi * (mv$hop_doy_all[i] / 365.25); atan2(sin(th_i - sp_mu_theta), cos(th_i - sp_mu_theta)) * (365.25 / (2.0 * pi)) } else NA_real_

    morph_sp <- if (!is.na(mv$cda_pred_dv[i]) && nzchar(mv$cda_pred_dv[i])) mv$cda_pred_dv[i] else NULL
    cda_sec_taxon <- if (!is.na(mv$cda_sec1_dv[i]) && nzchar(mv$cda_sec1_dv[i])) mv$cda_sec1_dv[i] else if (!is.na(mv$cda_sec2_dv[i]) && nzchar(mv$cda_sec2_dv[i])) mv$cda_sec2_dv[i] else NULL
    cda_prob <- mv$cda_prob_dv[i]; cda_sec <- mv$cda_sec_p_dv[i]
    cda_marg <- if ("cda_posterior_margin" %in% df_nms_d && is.finite(mv$cda_marg_dv[i])) as.numeric(mv$cda_marg_dv[i]) else if (!is.null(morph_sp) && is.finite(cda_prob)) max(0.0, 2.0 * cda_prob - 1.0) else NA_real_
    is_mo_flag <- if (!is.na(mv$mo_flag_dv[i])) isTRUE(mv$mo_flag_dv[i]) else if (!is.na(mv$misid_flag_dv[i])) isTRUE(mv$misid_flag_dv[i]) else FALSE
    triage_cat <- if (!is.na(mv$triage_cat_dv[i])) mv$triage_cat_dv[i] else "Clean_MultiModal_Consensus"

    edaph_sp <- if (!is.na(mv$edaph_sp_dv[i]) && nzchar(mv$edaph_sp_dv[i])) mv$edaph_sp_dv[i] else if (!is.na(mv$rf_pred_dv[i]) && nzchar(mv$rf_pred_dv[i])) mv$rf_pred_dv[i] else given_sp
    rf_sp <- if (!is.na(mv$rf_pred_dv[i]) && nzchar(mv$rf_pred_dv[i])) mv$rf_pred_dv[i] else edaph_sp
    rf_prob <- mv$rf_prob_dv[i]; edaph_z_i <- mv$edaph_z_vec[i]; te_z_i <- mv$te_z_dv[i]
    edaph_z <- if (is.finite(edaph_z_i)) edaph_z_i else te_z_i
    d_edaph <- if (!is.na(mv$d_ed1_dv[i])) mv$d_ed1_dv[i] else if (!is.na(mv$d_ed2_dv[i])) mv$d_ed2_dv[i] else if (!is.na(mv$d_ed3_dv[i])) mv$d_ed3_dv[i] else if (is_intra) (if (is.finite(edaph_z)) exp(-0.5 * (edaph_z / 1.8)^2) else 0.75) else if (is.finite(edaph_z)) exp(-0.5 * (edaph_z / 2.2)^2) else 0.75
    ph_str <- if (is.finite(mv$ph_num_all[i])) sprintf("%.2f", mv$ph_num_all[i]) else "NA"; sand_str <- if (is.finite(mv$sand_num_all[i])) sprintf("%.1f%%", mv$sand_num_all[i]) else "NA"
    gmm_unc <- if (!is.na(mv$gmm_unc_dv[i])) mv$gmm_unc_dv[i] else 0.05; g_cl <- if (!is.na(mv$gmm_cl_dv[i])) mv$gmm_cl_dv[i] else 1L
    ddoy <- if (is.finite(mv$ddoy1_dv[i])) mv$ddoy1_dv[i] else if (is.finite(mv$ddoy2_dv[i])) mv$ddoy2_dv[i] else 0.0
    is_anth <- mv$is_anth_dv[i]; bf_val <- if (is.finite(mv$bf1_dv[i])) mv$bf1_dv[i] else if (is.finite(mv$bf2_dv[i])) mv$bf2_dv[i] else gmm_two_delta_bic
    tau_ecotype_i <- mv$tau_ecotype_vec[i]; tau_cryptic_i <- mv$tau_cryptic_vec[i]

    morph_is_taxon <- .is_valid_packera_taxon_step07(morph_sp, bg_ctx$active_taxa); edaph_is_taxon <- .is_valid_packera_taxon_step07(edaph_sp, bg_ctx$active_taxa)
    rf_is_taxon <- .is_valid_packera_taxon_step07(rf_sp, bg_ctx$active_taxa); sec_is_taxon <- .is_valid_packera_taxon_step07(cda_sec_taxon, bg_ctx$active_taxa)
    m_tier_src <- mv$m_tier_src_dv[i]; n_t1_i <- mv$n_t1_dv[i]
    is_tier1_pure_morph <- (is.na(m_tier_src) || !nzchar(m_tier_src) || m_tier_src == "Basal_Rosette") && (is.na(n_t1_i) || n_t1_i >= 1L); is_tier1_pure_i <- is_tier1_pure_morph; ok_bas_m_i <- is_tier1_pure_i || isTRUE(mv$has_observed_or_sheet_morph[i])

    is_type_specimen_i <- isTRUE(mv$is_type_dv[i])
    type_stat_i <- if (!is.na(mv$type_stat_dv[i]) && nzchar(trimws(mv$type_stat_dv[i])) && tolower(trimws(mv$type_stat_dv[i])) != "none") trimws(mv$type_stat_dv[i]) else "TYPE"
    typ_m_i <- !is.na(mv$is_typ_morph_dv[i]) && isTRUE(mv$is_typ_morph_dv[i]); tm_d2_i <- mv$tm_d2_dv[i]
    nt_m_i <- if (.is_valid_packera_taxon_step07(mv$nt_morph_dv[i], bg_ctx$active_taxa)) mv$nt_morph_dv[i] else NA_character_
    nt_e_i <- if (.is_valid_packera_taxon_step07(mv$nt_niche_dv[i], bg_ctx$active_taxa)) mv$nt_niche_dv[i] else NA_character_
    clim_z_i <- mv$clim_z_dv[i]; rf_given_p_i <- mv$rf_given_p_dv[i]; u_stat_i <- mv$usda_stat_dv[i]
    has_geo_ll_i <- is.finite(bg_ctx$lat_vec_geo[i]) && is.finite(bg_ctx$lon_vec_geo[i])
    is_extralimital_st <- u_stat_i %in% c("out_of_range", "natureserve_exotic_or_waif")
    is_exs_conflict_i <- isTRUE(mv$exs_conf_dv[i]) && !is.na(mv$exs_gold_tx_dv[i]) && nzchar(mv$exs_gold_tx_dv[i]) && (mv$exs_gold_tx_dv[i] != given_sp)
    is_marginal_range_extension_i <- is_extralimital_st && is.finite(rf_given_p_i) && (rf_given_p_i >= 0.35) && (!is.finite(clim_z_i) || clim_z_i <= 3.0)
    if (is_marginal_range_extension_i) is_marginal_ext_v[k] <- TRUE
    has_obs_edaph_chk <- (!is.na(mv$edaph_sp_dv[i]) && nzchar(trimws(mv$edaph_sp_dv[i]))) || (!is.na(mv$rf_pred_dv[i]) && nzchar(trimws(mv$rf_pred_dv[i]))) || is.finite(edaph_z_i) || !is.na(mv$d_ed1_dv[i]) || !is.na(mv$d_ed2_dv[i]) || !is.na(mv$d_ed3_dv[i])
    has_obs_edaph_i <- has_obs_edaph_chk || is.finite(te_z_i); n_type_locs_i <- if (!is.na(given_sp) && (given_sp %in% names(n_type_locs_by_sp))) n_type_locs_by_sp[[given_sp]] else 0L
    is_sec_eco_pre_i <- is_intra && !is.null(mv$is_sec_eco_regime_dv) && isTRUE(mv$is_sec_eco_regime_dv[i])
    bio_sec_i <- if (is_intra && !is.null(mv$bio_sec_dv)) mv$bio_sec_dv[i] else ""
    is_disj_pass_i <- nzchar(bio_sec_i) && !is.null(cl_ctx$disjunct_sector_pass_map) && isTRUE(cl_ctx$disjunct_sector_pass_map[[paste(given_sp, bio_sec_i, sep = "||")]])
    in_type_edaphic_env_i <- if (!has_geo_ll_i && is_extralimital_st && !has_obs_edaph_chk) FALSE else if (is_sec_eco_pre_i) FALSE else if (n_type_locs_i >= 3L && is.finite(te_z_i)) (te_z_i <= 2.0) else (!is.finite(edaph_z_i) || edaph_z_i <= 2.0)
    bas_m_i <- bas_m_all[i]; bas_n_i <- bas_n_all[i]; is_het_bas_m_i <- !is.na(bas_m_i) && het_m_v[i]; is_het_bas_n_i <- !is.na(bas_n_i) && het_n_v[i]
    bas_m_ok_i <- is_het_bas_m_i && (!is.finite(mv$bas_d2_dv[i]) || mv$bas_d2_dv[i] <= mv$type_morph_chisq95) && (!is.finite(tm_d2_i) || is.finite(mv$bas_d2_dv[i]) || tm_d2_i <= mv$type_morph_chisq95)
    bas_i <- if (bas_m_ok_i && is_het_bas_n_i && tolower(bas_m_i) == tolower(bas_n_i)) bas_m_i else if (bas_m_ok_i) bas_m_i else if (is_het_bas_n_i) bas_n_i else if (is_het_bas_m_i) bas_m_i else NA_character_
    is_heterotypic_bas_match_i <- is_het_bas_m_i || is_het_bas_n_i
    sym_tx_i <- if (!is.null(cl_ctx$sym_best_tx) && !is.na(cl_ctx$sym_best_tx[i]) && nzchar(cl_ctx$sym_best_tx[i])) cl_ctx$sym_best_tx[i] else NA_character_
    sym_bf_i <- if (!is.null(cl_ctx$sym_bf_vec)) cl_ctx$sym_bf_vec[i] else NA_real_; sym_pp_i <- if (!is.null(cl_ctx$sym_pair_p)) cl_ctx$sym_pair_p[i] else NA_real_
    sym_d2_i <- if (!is.null(cl_ctx$sym_gold_d2)) cl_ctx$sym_gold_d2[i] else NA_real_; sym_in_95_i <- !is.null(cl_ctx$sym_in_gold_95) && isTRUE(cl_ctx$sym_in_gold_95[i])
    has_sym_bf_signal_i <- !is_intra && sym_in_95_i && is.finite(sym_bf_i) && (sym_bf_i >= 7.5)
    is_sensu_stricto_locked_i <- typ_m_i && in_type_edaphic_env_i && !is_disj_pass_i && !is_heterotypic_bas_match_i && !is_extralimital_st && !is_exs_conflict_i && !isTRUE(mv$open_hyb_dv[i]) && !has_sym_bf_signal_i

    cl_key_i <- paste(given_sp, g_cl, sep = "||")
    cryptic_non_clinal_pass[k] <- if (g_cl > 1L && (cl_key_i %in% names(cl_ctx$cryptic_non_clinal_map))) isTRUE(cl_ctx$cryptic_non_clinal_map[[cl_key_i]]) else FALSE
    clinal_r2_i <- if (g_cl > 1L && (cl_key_i %in% names(cl_ctx$clinal_r2_map))) cl_ctx$clinal_r2_map[[cl_key_i]] else NA_real_
    cryptic_cluster_cohesion_pass[k] <- if (g_cl > 1L && (cl_key_i %in% names(cl_ctx$cryptic_cluster_pass_map))) isTRUE(cl_ctx$cryptic_cluster_pass_map[[cl_key_i]]) else FALSE
    osr_chisq95_i <- mv$osr_chisq95_vec[i]
    osr_cryptic_ok_i <- if (is_intra) {
      !(is.finite(mv$min_cong_d2_dv[i]) && (mv$min_cong_d2_dv[i] <= mv$osr_chisq85_vec[i])) && !(isTRUE(sym_in_95_i) && is.finite(sym_bf_i) && sym_bf_i >= 6.0)
    } else if (is.finite(mv$min_cong_d2_dv[i])) {
      (mv$min_cong_d2_dv[i] > osr_chisq95_i) && (!is.finite(mv$osr_p_dv[i]) || mv$osr_p_dv[i] < 0.05)
    } else if (is.finite(mv$osr_p_dv[i])) (mv$osr_p_dv[i] < 0.05) else !nzchar(env_db_path)

    edaph_strong_support <- has_obs_edaph_i && ((is.finite(rf_prob) && rf_prob >= 0.55) || (!is.finite(rf_prob) && ((is.finite(d_edaph) && d_edaph < 0.35) || (is.finite(edaph_z) && edaph_z > 2.0))))
    eff_cda_prob <- if (is.finite(mv$cda_oof_p_dv[i]) && is.finite(cda_prob)) min(cda_prob, mv$cda_oof_p_dv[i]) else if (is.finite(mv$cda_oof_p_dv[i])) mv$cda_oof_p_dv[i] else cda_prob
    morph_edaph_alt_agree <- ok_bas_m_i && (!is.null(morph_sp) && morph_is_taxon && morph_sp != given_sp && ((edaph_is_taxon && edaph_sp == morph_sp && edaph_strong_support) || (!is.na(nt_e_i) && nt_e_i == morph_sp && is.finite(te_z_i) && te_z_i > 2.0)) && (is.na(eff_cda_prob) || eff_cda_prob >= 0.55))
    type_morph_alt_agree <- ok_bas_m_i && (!is.null(morph_sp) && morph_is_taxon && morph_sp != given_sp && !is.na(nt_m_i) && nt_m_i == morph_sp && (!is.na(eff_cda_prob) && eff_cda_prob >= 0.85))
    both_alt_agree <- morph_edaph_alt_agree || type_morph_alt_agree
    type_synonymy_agree <- ok_bas_m_i && (!is.null(morph_sp) && morph_is_taxon && morph_sp != given_sp && is.finite(cda_prob) && cda_prob >= 0.80 && ((edaph_is_taxon && edaph_sp == morph_sp && edaph_strong_support) || (!is.na(nt_e_i) && nt_e_i == morph_sp) || (!is.na(nt_m_i) && nt_m_i == morph_sp && cda_prob >= 0.85)))

    if (is_type_specimen_i) {
      alt_cands <- stats::na.omit(c(if (morph_is_taxon && morph_sp != given_sp) morph_sp else NA_character_, if (edaph_is_taxon && edaph_sp != given_sp && edaph_strong_support) edaph_sp else NA_character_, if (!is.na(nt_m_i) && nt_m_i != given_sp) nt_m_i else NA_character_, if (!is.na(nt_e_i) && nt_e_i != given_sp) nt_e_i else NA_character_))
      alt_cands <- alt_cands[nzchar(alt_cands)]; typ_bas_i <- if (!is.na(mv$typ_bas_dv[i]) && nzchar(trimws(mv$typ_bas_dv[i]))) trimws(mv$typ_bas_dv[i]) else ""
      conc_syn_i <- if (!is.na(mv$conc_syn_dv[i]) && nzchar(trimws(mv$conc_syn_dv[i]))) trimws(mv$conc_syn_dv[i]) else ""; typ_bas_homo_i <- homo_typ_v[i]
      acc_inf_tp <- (conc_syn_i != "Heterotypic_Synonym") && grepl("^packera[[:space:]]+[a-z-]+[[:space:]]+(var|subsp|ssp)[.]?[[:space:]]+[a-z-]+", tolower(typ_bas_i)) && startsWith(tolower(typ_bas_i), paste0(tolower(given_sp), " "))
      het_audit_src_i <- !acc_inf_tp && ((!is.na(mv$anch_src_dv[i]) && trimws(mv$anch_src_dv[i]) == "Passive_Heterotypic_Type_Audit") || (!is.na(mv$rf_pred_src_dv[i]) && trimws(mv$rf_pred_src_dv[i]) == "Passive_Heterotypic_Type_Audit") || isTRUE(mv$is_het_audit_dv[i]))
      is_heterotypic_type_i <- !acc_inf_tp && ((conc_syn_i == "Heterotypic_Synonym") || het_audit_src_i || identical(typ_bas_homo_i, FALSE))
      is_explicit_homotypic_type_i <- !is_heterotypic_type_i && (acc_inf_tp || (conc_syn_i %in% c("Homotypic_Sensu_Stricto", "Homotypic_Synonym", "Accepted_Sensu_Stricto")) || identical(typ_bas_homo_i, TRUE))
      if (is_heterotypic_type_i) {
        het_non_typ_i <- (is_intra && ((!is.na(mv$is_typ_morph_dv[i]) && !isTRUE(mv$is_typ_morph_dv[i])) || (g_cl > 1L))) || (!is.null(morph_sp) && grepl("^Morphotype_K([2-9]|[1-9][0-9]+)$", morph_sp))
        if (type_synonymy_agree || (length(alt_cands) > 0L) || het_non_typ_i || het_audit_src_i || (is.finite(te_z_i) && te_z_i > 2.5)) {
          res_t_bas <- if (nzchar(typ_bas_i)) typ_bas_i else if (!is.na(bas_i) && nzchar(bas_i)) bas_i else NA_character_
          if (!is.na(res_t_bas) && nzchar(res_t_bas)) resurrection_basionym[k] <- res_t_bas
          div_lbl <- if (length(alt_cands) > 0L) sprintf("affinity with %s", names(sort(table(alt_cands), decreasing = TRUE))[1L]) else if (het_non_typ_i) sprintf("non-typical morphotype cluster K%d", g_cl) else if (is.finite(te_z_i) && te_z_i > 2.5) sprintf("locus classicus niche divergence (type_edaphic_z=%.2f)", te_z_i) else "Passive_Heterotypic_Type_Audit divergence"
          set_k(k, "Type_Synonymy_Candidate", given_sp, "CRITICAL", "Evaluate_Heterotypic_Synonymy", sprintf("Rule A Nomenclatural Type Control (Heterotypic %s%s): Protected from Misidentification_Reassign; %s (evaluate heterotypic synonymy / resurrection)", type_stat_i, if (!is.na(res_t_bas) && nzchar(res_t_bas)) paste0("; basionym=", res_t_bas) else "", div_lbl), "Type Synonymy / Resurrection", "Type_Synonymy_Candidate")
        } else set_k(k, "Confirmed_Type_Control", given_sp, "RESOLVED", "Accept_Current_Determination", sprintf("Rule A Nomenclatural Type Control (Concordant Heterotypic %s): Concordant with %s sensu stricto baseline across available streams", type_stat_i, given_sp), "Confirmed Species", "Confirmed_Species")
      } else if (is_explicit_homotypic_type_i) {
        if (length(alt_cands) > 0L) set_k(k, "Confirmed_Type_Control", given_sp, "LOW", "Accept_Current_Determination", sprintf("Rule A Nomenclatural Type Control (Homotypic %s): Pinned as %s sensu stricto baseline; partial type-to-taxon affinity noted with %s", type_stat_i, given_sp, names(sort(table(alt_cands), decreasing = TRUE))[1L]), "Confirmed Species", "Confirmed_Species")
        else set_k(k, "Confirmed_Type_Control", given_sp, "RESOLVED", "Accept_Current_Determination", sprintf("Rule A Nomenclatural Type Control (Homotypic %s): Immutable %s sensu stricto baseline concordant across morphological, phenological, and locus classicus streams", type_stat_i, given_sp), "Confirmed Species", "Confirmed_Species")
      } else if (type_synonymy_agree) {
        set_k(k, "Type_Synonymy_Candidate", given_sp, "CRITICAL", "Evaluate_Heterotypic_Synonymy", sprintf("Rule A Nomenclatural Type Control (%s): Protected from Misidentification_Reassign; cross-modal type-to-taxon affinity with %s (evaluate heterotypic synonymy)", type_stat_i, morph_sp), "Confirmed Species", "Confirmed_Species")
      } else if (length(alt_cands) > 0L) {
        set_k(k, "Confirmed_Type_Control", given_sp, "LOW", "Accept_Current_Determination", sprintf("Rule A Nomenclatural Type Control (%s): Pinned as %s sensu stricto baseline; partial type-to-taxon affinity noted with %s", type_stat_i, given_sp, names(sort(table(alt_cands), decreasing = TRUE))[1L]), "Confirmed Species", "Confirmed_Species")
      } else set_k(k, "Confirmed_Type_Control", given_sp, "RESOLVED", "Accept_Current_Determination", sprintf("Rule A Nomenclatural Type Control (%s): Immutable %s sensu stricto baseline concordant across morphological, phenological, and locus classicus streams", type_stat_i, given_sp), "Confirmed Species", "Confirmed_Species")
      next
    }

    self_df_i <- if (is.finite(mv$self_df_raw[i]) && mv$self_df_raw[i] >= 1.0) as.integer(round(mv$self_df_raw[i])) else mv$p_type_morph
    S_inv_self_i <- if (!is.null(bg_ctx$self_morph_S_inv_by_tx) && (given_sp %in% names(bg_ctx$self_morph_S_inv_by_tx))) bg_ctx$self_morph_S_inv_by_tx[[given_sp]] else bg_ctx$self_morph_S_inv
    self_d2_eff <- if (is.finite(mv$self_d2_dv[i])) mv$self_d2_dv[i] else if (is.finite(tm_d2_i)) tm_d2_i else if (!is.null(bg_ctx$morph_X) && !is.null(bg_ctx$morph_centroids) && !is.null(S_inv_self_i) && (given_sp %in% rownames(bg_ctx$morph_centroids)) && all(is.finite(bg_ctx$morph_X[i, ]))) {
      dv_s <- bg_ctx$morph_X[i, ] - bg_ctx$morph_centroids[given_sp, ]; self_df_i <- max(1L, ncol(bg_ctx$morph_X)); max(0.0, as.numeric(t(dv_s) %*% S_inv_self_i %*% dv_s))
    } else NA_real_
    tm_df_i <- self_df_i; tm_chisq95_i <- stats::qchisq(0.95, df = tm_df_i)
    neff_self_i <- if (!is.null(mv$self_neff_dv) && is.finite(mv$self_neff_dv[i]) && mv$self_neff_dv[i] >= 2.0) mv$self_neff_dv[i] else if (given_sp %in% names(misid_ctx$neff_by_tx)) as.numeric(misid_ctx$neff_by_tx[[given_sp]]) else max(as.numeric(self_df_i) + 4.0, 20.0)
    chew_self_95_i <- if (exists(".step07_chew_cut_r", mode = "function")) .step07_chew_cut_r(0.95, self_df_i, neff_self_i, div_pred = TRUE) else stats::qchisq(0.95, df = self_df_i)
    outside_self_morph_95 <- !is.finite(self_d2_eff) || (self_d2_eff > chew_self_95_i); outside_self_95_v[k] <- outside_self_morph_95

    cl_floor_i <- if (is.finite(mv$cl_thr_dv[i])) min(0.82, max(0.58, mv$cl_thr_dv[i])) else 0.0
    cda_cut_base <- if (det_t == "Tier_1_Gold") 0.78 else if (det_t == "Tier_2_Silver") 0.70 else 0.62
    cda_cut <- max(cda_cut_base, if (det_t == "Tier_3_Bronze") min(0.72, cl_floor_i) else cl_floor_i)

    min_cong_tx_i <- if (!is.na(mv$min_cong_tx_dv[i]) && nzchar(trimws(mv$min_cong_tx_dv[i]))) trimws(mv$min_cong_tx_dv[i]) else NA_character_
    min_cong_d2_i <- mv$min_cong_d2_dv[i]; osr_df_i <- mv$osr_df_vec[i]; osr_chisq90 <- mv$osr_chisq90_vec[i]
    osr_self_outlier <- (is.finite(tm_d2_i) && (tm_d2_i > tm_chisq95_i)) || (is.finite(self_d2_eff) && (self_d2_eff > chew_self_95_i))
    ref_self_d2_norm <- if (is.finite(tm_d2_i) && tm_d2_i > 0) tm_d2_i / max(1.0, tm_df_i) else if (is.finite(self_d2_eff) && self_d2_eff > 0) self_d2_eff / max(1.0, self_df_i) else NA_real_
    osr_strictly_closer <- if (is.finite(ref_self_d2_norm)) (min_cong_d2_i / max(1.0, osr_df_i)) < (0.70 * ref_self_d2_norm) else is_mo_flag
    morph_confirms_given <- !is.null(morph_sp) && morph_is_taxon && (morph_sp == given_sp)
    osr_cda_support <- !morph_confirms_given && ((!is.null(morph_sp) && morph_is_taxon && morph_sp == min_cong_tx_i && is.finite(eff_cda_prob) && eff_cda_prob >= 0.50) ||
      (!is.na(nt_m_i) && nzchar(nt_m_i) && nt_m_i == min_cong_tx_i && (!is.finite(sym_bf_i) || sym_bf_i >= 10.0)) || ((is_intra || !morph_is_taxon) && is.finite(min_cong_d2_i) && (min_cong_d2_i <= mv$osr_chisq85_vec[i])))
    geo_osr_res <- if (!is.na(min_cong_tx_i)) .eval_taxon_geo_plausibility_ctx(i, min_cong_tx_i, bg_ctx, is_intra) else list(plausible = FALSE, weight = 0.0, dist_km = Inf)
    osr_geo_ok <- isTRUE(geo_osr_res$plausible) && (!is_intra || (if (bg_ctx$has_ext_geo_ref) (is.finite(geo_osr_res$dist_km) && geo_osr_res$dist_km <= 250.0) else (!is.finite(geo_osr_res$dist_km) || geo_osr_res$dist_km <= 250.0)))
    osr_d2_ceil <- if (is_intra) stats::qchisq(0.50, df = max(1.0, osr_df_i)) else osr_chisq90
    osr_gold_eco_lock <- (det_t == "Tier_1_Gold") && !is_extralimital_st && !is_exs_conflict_i &&
      !(is.finite(clim_z_i) && clim_z_i > 3.5 && (!is.finite(rf_given_p_i) || rf_given_p_i < 0.25)) &&
      (is.na(mv$exs_gold_tx_dv[i]) || mv$exs_gold_tx_dv[i] != min_cong_tx_i) &&
      ((has_obs_edaph_i && in_type_edaphic_env_i && (!edaph_is_taxon || edaph_sp == given_sp || !is.finite(rf_prob) || rf_prob < 0.55)) ||
       (!has_geo_ll_i && (!has_obs_edaph_i || in_type_edaphic_env_i) && !(morph_is_taxon && !is.null(morph_sp) && morph_sp != given_sp && is.finite(eff_cda_prob) && eff_cda_prob >= 0.85)))
    congener_osr_reassign <- !is_intra && !is_type_specimen_i && (det_t != "Tier_1_Gold") && is_tier1_pure_i && !osr_gold_eco_lock && is.finite(min_cong_d2_i) && !is.na(min_cong_tx_i) && nzchar(min_cong_tx_i) &&
      (min_cong_tx_i != given_sp) && (min_cong_d2_i <= osr_d2_ceil) && osr_self_outlier && osr_strictly_closer && osr_cda_support && osr_geo_ok &&
      (!is.finite(sym_bf_i) || sym_bf_i >= 10.0) && (!isTRUE(typ_m_i) || (is.finite(tm_d2_i) && tm_d2_i > tm_chisq95_i))

    morph_concordant_self <- !has_sym_bf_signal_i && ((morph_is_taxon && morph_sp == given_sp && is.finite(cda_prob) && cda_prob >= 0.65) || (isTRUE(typ_m_i) && is.finite(tm_d2_i) && tm_d2_i <= tm_chisq95_i))
    vote_morph <- if (morph_concordant_self) given_sp else if (morph_is_taxon && morph_sp != given_sp && is.finite(eff_cda_prob) && eff_cda_prob >= 0.55) morph_sp else if (!is.na(nt_m_i) && nzchar(nt_m_i) && is.finite(tm_d2_i) && tm_d2_i > tm_chisq95_i) nt_m_i else if (morph_is_taxon && is.finite(eff_cda_prob) && eff_cda_prob >= 0.55) morph_sp else NA_character_
    rf_cand_sp <- if (rf_is_taxon && rf_sp != given_sp) rf_sp else if (edaph_is_taxon && edaph_sp != given_sp) edaph_sp else if (edaph_is_taxon) edaph_sp else if (rf_is_taxon) rf_sp else NA_character_
    rf_vote <- if (has_obs_edaph_i && !is.na(rf_cand_sp) && ((is.finite(rf_prob) && rf_prob >= 0.55) || (!is.finite(rf_prob) && ((is.finite(d_edaph) && d_edaph < 0.30) || (is.finite(edaph_z_i) && edaph_z_i > 2.0))))) rf_cand_sp else NA_character_
    nt_e_vote <- if (!is.na(nt_e_i) && nzchar(nt_e_i) && is.finite(te_z_i) && te_z_i > 2.0) nt_e_i else NA_character_
    vote_edaph <- if (!is.na(nt_e_vote) && !is.na(rf_vote)) {
      if (nt_e_vote == rf_vote) nt_e_vote else if (is.finite(te_z_i) && te_z_i > 2.5 && (!is.finite(rf_prob) || rf_prob < 0.70)) nt_e_vote else if (is.finite(rf_prob) && rf_prob >= 0.70) rf_vote else NA_character_
    } else if (!is.na(nt_e_vote)) nt_e_vote else rf_vote
    deviates_from_given_type <- (is.finite(tm_d2_i) && tm_d2_i > tm_chisq95_i) || (is.finite(mv$tm_conc_dv[i]) && mv$tm_conc_dv[i] < 0.25) || (is.finite(te_z_i) && te_z_i > 2.0)
    severe_dual_excl <- ok_bas_m_i && !is_intra && (n_known_taxa >= 6L) && !is_type_specimen_i && !morph_concordant_self &&
      is.finite(self_d2_eff) && (self_d2_eff > stats::qchisq(0.995, df = self_df_i)) &&
      is.finite(edaph_z_i) && (edaph_z_i > 2.5) && is.finite(te_z_i) && (te_z_i > 4.0) &&
      !is.na(vote_morph) && (vote_morph != given_sp) && !is.na(vote_edaph) && (vote_edaph != given_sp) && deviates_from_given_type
    gold_pk_infra <- (det_t == "Tier_1_Gold") && !is.na(mv$conc_syn_dv[i]) && (trimws(mv$conc_syn_dv[i]) == "Infraspecific_Taxon") && grepl("^packera[[:space:]]+[a-z-]+[[:space:]]+(var|subsp|ssp)[.]?[[:space:]]+[a-z-]+", tolower(raw_sp))
    type_control_reassign <- ok_bas_m_i && !gold_pk_infra && ((!is_type_specimen_i && !morph_concordant_self && outside_self_morph_95 && (!isTRUE(typ_m_i) || (is.finite(tm_d2_i) && tm_d2_i > tm_chisq95_i)) &&
      !is.na(vote_morph) && !is.na(vote_edaph) && (vote_morph == vote_edaph) && (vote_morph != given_sp) && deviates_from_given_type) || severe_dual_excl)
    type_control_target_sp <- if (severe_dual_excl && (vote_morph != vote_edaph)) {
      rk_sd <- .rank_sympatric_congeners_ctx(i, given_sp, morph_sp, cda_prob, cda_sec_taxon, cda_sec, edaph_sp, edaph_is_taxon, rf_sp, rf_is_taxon, rf_prob, min_cong_tx_i, nt_m_i, nt_e_i, te_z_i, FALSE, NA_character_, NA_real_, cl_ctx, bg_ctx, mv, FALSE)
      if (!is.null(rk_sd$best) && nzchar(rk_sd$best) && rk_sd$best != given_sp) rk_sd$best else vote_edaph
    } else if (type_control_reassign) vote_morph else NULL

    has_geno_i <- mv$has_geno_dv[i]; geno_sp_i <- if (has_geno_i && !is.na(mv$geno_pred_dv[i]) && nzchar(mv$geno_pred_dv[i])) mv$geno_pred_dv[i] else NA_character_
    geno_is_taxon <- has_geno_i && !is.na(geno_sp_i) && .is_valid_packera_taxon_step07(geno_sp_i, bg_ctx$active_taxa)
    geno_prob_i <- mv$geno_prob_dv[i]; geno_marg_i <- if (is.finite(mv$geno_marg_dv[i])) mv$geno_marg_dv[i] else if (is.finite(geno_prob_i)) max(0.0, 2.0 * geno_prob_i - 1.0) else 0.0
    geno_tier_i <- mv$geno_tier_dv[i]; geno_g1_direct <- !is.na(geno_tier_i) && (geno_tier_i %in% c("G1_Direct_Voucher", "G1_Exsiccatae_Isoduplicate"))
    geno_unilat_tier_ok <- !is.na(geno_tier_i) && (geno_tier_i %in% c("G1_Direct_Voucher", "G1_Exsiccatae_Isoduplicate", "G2_Population_Voucher_Proxy"))
    geno_gdi_i <- if (has_geno_i) mv$geno_gdi_dv[i] else NA_real_; eff_gdi_i <- mv$eff_gdi_dv[i]
    is_cluster_prop_gdi_only_i <- mv$is_cluster_prop_gdi_only[i]; tier0_abstain_i <- mv$tier0_abstain_dv[i]
    geno_h_i <- if (has_geno_i) mv$geno_h_dv[i] else NA_real_; geno_q12_i <- if (has_geno_i) mv$geno_q12_dv[i] else NA_real_
    geno_divergent_nonhybrid_i <- mv$geno_divergent_nonhybrid_v[i]; geno_contemp_hybrid_i <- mv$geno_contemp_hybrid_v[i]; geno_ancient_introg_i <- mv$geno_ancient_introg_v[i]
    geno_gdi_oversplit_i <- mv$geno_gdi_oversplit_v[i]; geno_gdi_cryptic_support_i <- mv$geno_gdi_cryptic_support_v[i]; geno_gdi_budding_i <- !is.null(mv$geno_gdi_budding_v) && isTRUE(mv$geno_gdi_budding_v[i])
    geno_strong_i <- geno_is_taxon && !mv$geno_adm_dv[i] && !mv$geno_qry_dv[i] && is.finite(geno_prob_i) && (geno_prob_i >= 0.85) && (geno_marg_i >= 0.40)

    morph_plaus_i <- !is.null(morph_sp) && morph_is_taxon && (morph_sp != given_sp) && isTRUE(.eval_taxon_geo_plausibility_ctx(i, morph_sp, bg_ctx, is_intra)$plausible)
    cand_alt_sp <- if (geno_unilat_tier_ok && geno_strong_i && (geno_sp_i != given_sp) && (geno_g1_direct || !morph_edaph_alt_agree || (!is.null(morph_sp) && morph_sp == geno_sp_i))) geno_sp_i
      else if (has_sym_bf_signal_i && !morph_plaus_i && !is.na(sym_tx_i)) sym_tx_i
      else if (!is.null(morph_sp) && morph_is_taxon && morph_sp != given_sp) morph_sp else if (has_sym_bf_signal_i && !is.na(sym_tx_i)) sym_tx_i else if (!is.null(type_control_target_sp)) type_control_target_sp
      else if (!is.na(min_cong_tx_i) && min_cong_tx_i != given_sp) min_cong_tx_i else if (geno_unilat_tier_ok && geno_strong_i && (geno_sp_i != given_sp)) geno_sp_i else NA_character_
    geno_supports_given <- geno_is_taxon && (geno_sp_i == given_sp) && !mv$geno_adm_dv[i] && !mv$geno_qry_dv[i] && is.finite(geno_prob_i) && (geno_prob_i >= 0.65)
    geno_supports_alt <- geno_is_taxon && !is.na(cand_alt_sp) && (geno_sp_i == cand_alt_sp) && !mv$geno_adm_dv[i] && is.finite(geno_prob_i) && (geno_prob_i >= 0.70)
    is_single_ramet_sheet <- is.na(mv$n_sheet_ramets_vec[i]) || (mv$n_sheet_ramets_vec[i] <= 1L)
    eco_supports_given <- has_obs_edaph_i && is_single_ramet_sheet && ((edaph_is_taxon && edaph_sp == given_sp && ((is.finite(rf_prob) && rf_prob >= 0.65) || (!is.finite(rf_prob) && is.finite(d_edaph) && d_edaph >= 0.60))) || (is.finite(edaph_z) && edaph_z <= 1.5 && (!edaph_is_taxon || edaph_sp == given_sp)))
    eco_supports_alt <- has_obs_edaph_i && !is.na(cand_alt_sp) && ((((edaph_is_taxon && edaph_sp == cand_alt_sp) || (rf_is_taxon && rf_sp == cand_alt_sp)) && edaph_strong_support) || (!is.na(nt_e_i) && nt_e_i == cand_alt_sp && is.finite(te_z_i) && te_z_i > 2.0))

    sp_aux <- .eval_step07_sec_organ_pheno_row(i, given_sp, cand_alt_sp, is_single_ramet_sheet, has_obs_doy_i, is_anth, clim_z_i, rf_given_p_i, bg_ctx, mv)
    sec_organ_supports_given <- sp_aux$sec_giv; sec_organ_supports_alt <- sp_aux$sec_alt; vestiture_supports_given <- sp_aux$vest_giv
    pheno_supports_given <- sp_aux$ph_giv; pheno_supports_alt <- sp_aux$ph_alt
    exs_supports_given <- !is.na(mv$exs_gold_tx_dv[i]) && nzchar(mv$exs_gold_tx_dv[i]) && (mv$exs_gold_tx_dv[i] == given_sp)
    exs_supports_alt <- !is.na(mv$exs_gold_tx_dv[i]) && nzchar(mv$exs_gold_tx_dv[i]) && !is.na(cand_alt_sp) && (mv$exs_gold_tx_dv[i] == cand_alt_sp)
    any_non_outline_supports_alt <- eco_supports_alt || sec_organ_supports_alt || pheno_supports_alt || exs_supports_alt || geno_supports_alt || (!is.na(nt_m_i) && !is.na(cand_alt_sp) && nt_m_i == cand_alt_sp && is.finite(tm_d2_i) && tm_d2_i > mv$type_morph_chisq95)
    any_non_outline_supports_given <- eco_supports_given || sec_organ_supports_given || pheno_supports_given || exs_supports_given || geno_supports_given

    exs_conflict_reassign <- !is_type_specimen_i && is_exs_conflict_i && !exs_supports_given
    extralimital_biogeo_reassign <- if (is_intra) FALSE else !is_type_specimen_i && !is_sensu_stricto_locked_i && !exs_supports_given && !is_marginal_range_extension_i && is_extralimital_st &&
      is.finite(clim_z_i) && (clim_z_i > 3.5) && (!is.finite(rf_given_p_i) || rf_given_p_i < 0.25) && !(morph_is_taxon && !is.null(morph_sp) && morph_sp == given_sp && is.finite(eff_cda_prob) && eff_cda_prob >= 0.75)
    ungeoref_extralimital_reassign <- if (is_intra) FALSE else !is_type_specimen_i && !is_sensu_stricto_locked_i && !exs_supports_given && !is_marginal_range_extension_i && is_extralimital_st && !has_geo_ll_i &&
      ((!is.null(morph_sp) && morph_is_taxon && morph_sp != given_sp && is.finite(eff_cda_prob) && eff_cda_prob >= 0.80) || (!is.na(min_cong_tx_i) && min_cong_tx_i != given_sp && is.finite(min_cong_d2_i) && min_cong_d2_i <= osr_chisq90 && (!morph_is_taxon || is.null(morph_sp) || morph_sp != given_sp)))
    portal_lag_reassign <- if (is_intra) FALSE else (exs_conflict_reassign || extralimital_biogeo_reassign || ungeoref_extralimital_reassign)

    in_edaphic_envelope <- (is.finite(edaph_z_i) && edaph_z_i <= 2.0) || (edaph_is_taxon && edaph_sp == given_sp)
    single_borderline_div <- ((!is.null(morph_sp) && morph_is_taxon && morph_sp != given_sp) || is_mo_flag) && (is.null(morph_sp) || !morph_is_taxon || morph_sp == given_sp || is.na(eff_cda_prob) || eff_cda_prob < cda_cut)
    dlf_i <- mv$dlf_dv[i]; asym_i <- mv$asym_dv[i]; is_sym_dissected_i <- ((is.finite(dlf_i) && dlf_i > 0.0) || mv$is_dis_dv[i]) && !(is.finite(asym_i) && asym_i > 0.22)
    is_late_foliar_wear <- has_obs_doy_i && is.finite(hop_arc_i) && is.finite(sp_q75_arc) && (hop_arc_i >= sp_q75_arc) && (g_cl == 1L) && single_borderline_div && !is_sym_dissected_i
    is_taphonomic_plasticity <- (triage_cat != "Severe_Triple_Stream_Conflict") && !both_alt_agree && !morph_edaph_alt_agree && !type_control_reassign && !congener_osr_reassign && !portal_lag_reassign && in_edaphic_envelope && is_late_foliar_wear

    is_intra_morph_k <- is_intra && ((!is.null(morph_sp) && grepl("^Morphotype_K([2-9]|[1-9][0-9]+)$", morph_sp)) || (g_cl >= 2L && is.finite(bf_val) && bf_val >= 6.0))
    non_assigned_known <- (is_intra_morph_k || is.na(cda_prob) || cda_prob < 0.70) && !both_alt_agree && !morph_edaph_alt_agree && !type_control_reassign && !congener_osr_reassign
    has_cytotype_barrier_i <- isTRUE(mv$cyto_barrier_pass_v[i]); has_morph_or_gmm_outlier <- is_mo_flag || ((if (is_intra) (g_cl >= 2L) else (g_cl > max(2L, n_known_taxa))) && bf_val >= 6.0)
    bimod_val_i <- mv$allo_bimod_dbic_dv[i]; pheno_bimod_ok_i <- !is.finite(bimod_val_i) || (bimod_val_i > 2.0)
    raw_pheno_shift_i <- is_anth && (abs(ddoy) >= tau_cryptic_i); has_edaphic_barrier <- (is.finite(d_edaph) && d_edaph < 0.30) || (is.finite(edaph_z) && edaph_z > 2.5)
    morph_exceeds_chisq95_i <- if (is.finite(self_d2_eff)) (self_d2_eff > chew_self_95_i) else if (is.finite(tm_d2_i)) (tm_d2_i > tm_chisq95_i) else if (is.finite(mv$min_cong_d2_dv[i])) (mv$min_cong_d2_dv[i] > osr_chisq95_i) else (is_mo_flag && outside_self_morph_95)
    cyto_nonpheno_ms <- has_cytotype_barrier_i && (has_edaphic_barrier || geno_gdi_cryptic_support_i || (morph_exceeds_chisq95_i && outside_self_morph_95 && osr_cryptic_ok_i && cryptic_cluster_cohesion_pass[k]))
    other_sec_barrier_i <- has_edaphic_barrier || geno_gdi_cryptic_support_i || cyto_nonpheno_ms
    pheno_unimodal_blocked_i <- raw_pheno_shift_i && !other_sec_barrier_i && !pheno_bimod_ok_i; has_allochronic_barrier <- raw_pheno_shift_i && (pheno_bimod_ok_i || other_sec_barrier_i)
    has_eco_pheno_barrier_ms <- has_allochronic_barrier || has_edaphic_barrier || geno_gdi_cryptic_support_i
    cyto_barrier_valid_ms <- has_cytotype_barrier_i && (has_eco_pheno_barrier_ms || (morph_exceeds_chisq95_i && outside_self_morph_95 && osr_cryptic_ok_i && cryptic_cluster_cohesion_pass[k]))
    mod_morph <- is_tier1_pure_i && ((has_morph_or_gmm_outlier && (!has_cytotype_barrier_i || (outside_self_morph_95 && morph_exceeds_chisq95_i))) || (has_cytotype_barrier_i && morph_exceeds_chisq95_i && outside_self_morph_95 && (is_mo_flag || (g_cl > 1L && bf_val >= 6.0) || is.finite(self_d2_eff))))
    budding_corrob_ms <- geno_gdi_budding_i && cryptic_non_clinal_pass[k] && (has_edaphic_barrier || raw_pheno_shift_i || has_cytotype_barrier_i); n_cryptic_mod <- as.integer(mod_morph) + as.integer(non_assigned_known) + as.integer(has_allochronic_barrier) + as.integer(has_edaphic_barrier) + as.integer(geno_gdi_cryptic_support_i || budding_corrob_ms) + as.integer(cyto_barrier_valid_ms)
    raw_is_crypt_pre_gdi <- !is_sensu_stricto_locked_i && !is_taphonomic_plasticity && (cryptic_cluster_cohesion_pass[k] || geno_gdi_cryptic_support_i) &&
      (osr_cryptic_ok_i || (geno_gdi_cryptic_support_i && !is.finite(mv$min_cong_d2_dv[i]))) && (!has_cytotype_barrier_i || (outside_self_morph_95 && morph_exceeds_chisq95_i)) &&
      is_tier1_pure_i && (mod_morph || (geno_gdi_cryptic_support_i && (mv$geno_qry_dv[i] || outside_self_morph_95))) && (non_assigned_known || geno_gdi_cryptic_support_i) && (has_eco_pheno_barrier_ms || cyto_barrier_valid_ms) && (n_cryptic_mod >= 2L)
    is_crypt <- raw_is_crypt_pre_gdi && !geno_gdi_oversplit_i && !tier0_abstain_i; cryptic_oversplit_blocked_i <- raw_is_crypt_pre_gdi && geno_gdi_oversplit_i

    madj <- if (exists("eval_step07_misid_adjudication_row", mode = "function")) eval_step07_misid_adjudication_row(i, mv, bg_ctx, misid_ctx, is_intra, given_sp, det_t, morph_sp, cda_prob, eff_cda_prob, cda_marg, rf_sp, rf_prob, edaph_z, has_obs_edaph_i, min_cong_tx_i, min_cong_d2_i, osr_df_i, sym_tx_i, sym_bf_i, sym_pp_i, sym_d2_i, sym_in_95_i, self_d2_eff, self_df_i, is_type_specimen_i, is_extralimital_st, is_sensu_stricto_locked_i, exs_supports_given, exs_supports_alt, geno_supports_given, sec_organ_supports_given, vestiture_supports_given, any_non_outline_supports_alt, ok_bas_m_i) else list(open_set_novelty_locked = FALSE, deme_shield_active = FALSE, eco_veto_misid = FALSE, pf_reassign_pass = FALSE, pf_reassign_reason = "", pf_target = NA_character_, ambiguous_exclude_pass = FALSE, inbound_rejected = FALSE, bf_pf = sym_bf_i, p_pf_g = mv$cda_given_p_dv[i])
    if (isTRUE(madj$inbound_rejected)) {
      orig_pt <- if (!is.null(mv$orig_portal_tx_dv) && !is.na(mv$orig_portal_tx_dv[i]) && nzchar(mv$orig_portal_tx_dv[i])) mv$orig_portal_tx_dv[i] else given_sp
      set_k(k, "Inbound_Reassignment_Rejected", sprintf("Packera sp. (Rejected inbound from %s)", orig_pt), "HIGH", "Reject_Inbound_Reassignment", sprintf("Inbound Reassigned_Passive verification failed local %s 95%% Chew-Hotelling OSR or complex triage (self_d2=%s > cut=%.2f, orig=%s); downgraded to quarantine", given_sp, ifelse(is.finite(self_d2_eff), sprintf("%.2f", self_d2_eff), "NA"), chew_self_95_i, orig_pt), "Misidentification / Cryptic Species", "Inbound_Reassignment_Rejected"); next
    }
    edaph_contradicts_morph <- isTRUE(madj$eco_veto_misid) && !sec_organ_supports_alt && !exs_supports_alt
    morph_shield_i <- isTRUE(madj$open_set_novelty_locked) || isTRUE(madj$deme_shield_active)
    gold_bf_reassign <- !morph_shield_i && (isTRUE(madj$pf_reassign_pass) || (ok_bas_m_i && !is_intra && !is_type_specimen_i && sym_in_95_i && !exs_supports_given && !geno_supports_given && !osr_gold_eco_lock && (
      if (det_t == "Tier_1_Gold") (outside_self_morph_95 && !vestiture_supports_given && is.finite(sym_bf_i) && sym_bf_i >= 40.0 && any_non_outline_supports_alt && !edaph_contradicts_morph)
      else if (det_t == "Tier_2_Silver") ((is_tier1_pure_i && is.finite(sym_bf_i) && sym_bf_i >= 15.0 && is.finite(sym_pp_i) && sym_pp_i >= 0.80 && !edaph_contradicts_morph) || (is.finite(sym_bf_i) && sym_bf_i >= 8.0 && is.finite(sym_pp_i) && sym_pp_i >= 0.72 && any_non_outline_supports_alt))
      else ((is_tier1_pure_i && is.finite(sym_bf_i) && sym_bf_i >= 8.0 && is.finite(sym_pp_i) && sym_pp_i >= 0.72 && !edaph_contradicts_morph) || (is.finite(sym_bf_i) && sym_bf_i >= 7.5 && is.finite(sym_pp_i) && sym_pp_i >= 0.65 && any_non_outline_supports_alt)))))
    if (gold_bf_reassign) is_taphonomic_plasticity <- FALSE
    tier_authority_gate_ok <- if (morph_shield_i) FALSE else if (det_t == "Tier_1_Gold") (isTRUE(madj$pf_reassign_pass) || (outside_self_morph_95 && !exs_supports_given && !vestiture_supports_given && any_non_outline_supports_alt))
      else if (det_t == "Tier_2_Silver") (outside_self_morph_95 || gold_bf_reassign) && !exs_supports_given && (if (!is_single_ramet_sheet) (any_non_outline_supports_alt || (is.finite(eff_cda_prob) && eff_cda_prob >= 0.88) || gold_bf_reassign) else if (any_non_outline_supports_given && edaph_contradicts_morph) any_non_outline_supports_alt else (any_non_outline_supports_alt || (is.finite(eff_cda_prob) && eff_cda_prob >= 0.80) || gold_bf_reassign))
      else (outside_self_morph_95 || gold_bf_reassign) && !exs_supports_given
    tier_auth_ok_v[k] <- tier_authority_gate_ok

    hyb_lbl_i <- paste(stats::na.omit(c(raw_sp, mv$verb_conc_dv[i])), collapse = " | ")
    has_hyb_formula_i <- grepl("[A-Z][a-z]*\\.?[[:space:]]+[a-z][a-z-]+([[:space:]]*×[[:space:]]*|[[:space:]]+[xX][[:space:]]+)([A-Z][a-z]*\\.?[[:space:]]+)?[a-z][a-z-]+", hyb_lbl_i) || (!is.na(mv$conc_syn_dv[i]) && trimws(mv$conc_syn_dv[i]) == "Hybrid_Formula")
    single_morph_reassign <- ok_bas_m_i && !is_intra && morph_is_taxon && (morph_sp != given_sp) && !is.na(eff_cda_prob) && (eff_cda_prob >= if (is_tier1_pure_i) cda_cut else max(0.85, cda_cut)) && !edaph_contradicts_morph && tier_authority_gate_ok
    eff_triple_conflict <- !is_intra && (triage_cat == "Severe_Triple_Stream_Conflict") && outside_self_morph_95 && (both_alt_agree || morph_edaph_alt_agree || single_morph_reassign || congener_osr_reassign) && tier_authority_gate_ok
    morph_corrupt_cand <- ok_bas_m_i && !is_intra && is_mo_flag && morph_is_taxon && (morph_sp != given_sp) && (!is.na(eff_cda_prob) && eff_cda_prob >= (if (is_tier1_pure_i) max(0.68, cda_cut) else 0.85)) && !edaph_contradicts_morph && tier_authority_gate_ok
    geno_uncontradicted_reassign <- !is_type_specimen_i && !is_sensu_stricto_locked_i && geno_unilat_tier_ok && geno_strong_i && (geno_sp_i != given_sp) && (geno_prob_i >= if (geno_g1_direct) 0.85 else 0.92) && !(morph_concordant_self && eco_supports_given)
    defer_hyb_formula_to_stage2 <- !is_intra && bg_ctx$can_evaluate_hybrids && has_hyb_formula_i && !exs_conflict_reassign && !geno_uncontradicted_reassign && (!is.finite(cda_prob) || cda_prob < 0.80)
    has_caul_sec_i <- !is_tier1_pure_i && !is.null(bg_ctx$sec_organ_mat) && any(is.finite(bg_ctx$sec_organ_mat[i, ]))
    has_morph_i <- isTRUE(mv$has_observed_or_sheet_morph[i]) && ((is_tier1_pure_i && !is.null(morph_sp) && !is.na(morph_sp) && nzchar(morph_sp) && is.finite(cda_prob)) || has_caul_sec_i)
    geno_contemp_direct_i <- geno_g1_direct && geno_contemp_hybrid_i && is.finite(geno_q12_i) && (geno_q12_i >= 0.35)
    if (!is_intra && bg_ctx$can_evaluate_hybrids && !geno_divergent_nonhybrid_i && !geno_ancient_introg_i && (has_morph_i || geno_contemp_direct_i) && !is_sensu_stricto_locked_i && (!morph_concordant_self || geno_contemp_direct_i || defer_hyb_formula_to_stage2) && (given_sp %in% bg_ctx$cohort_species)) {
      nn_mahal_sp <- .resolve_nearest_mahal_ctx(i, given_sp, bg_ctx$cohort_species, bg_ctx); explicit_p2 <- NA_character_
      for (hs in unique(stats::na.omit(c(raw_sp, mv$verb_conc_dv[i])))) {
        if (!is.na(explicit_p2)) break
        if (grepl("[A-Z][a-z]*\\.?[[:space:]]+[a-z][a-z-]+([[:space:]]*×[[:space:]]*|[[:space:]]+[xX][[:space:]]+)([A-Z][a-z]*\\.?[[:space:]]+)?[a-z][a-z-]+", hs) || grepl("(^|[[:space:]])[x×][[:space:]]+[a-z]", hs, ignore.case = TRUE)) {
          for (pt in trimws(unlist(strsplit(hs, "([[:space:]]*×[[:space:]]*|[[:space:]]+[xX][[:space:]]+)")))) {
            m_bi <- regmatches(pt, regexpr("^([A-Z][a-z]*\\.?[[:space:]]+)?[a-z][a-z-]+", pt)); if (length(m_bi) == 0L || !nzchar(m_bi[1L])) next
            cp <- if (grepl("^[A-Z][a-z]*\\.?[[:space:]]+", m_bi[1L])) standardize_packera_taxon(m_bi[1L]) else standardize_packera_taxon(paste("Packera", m_bi[1L]))
            if (!is.na(cp) && (cp %in% bg_ctx$cohort_species) && cp != given_sp) { explicit_p2 <- cp; break }
          }
        }
      }
      dcands <- unique(stats::na.omit(c(explicit_p2,
        if (has_geno_i && (mv$geno_adm_dv[i] || geno_contemp_hybrid_i) && !is.na(mv$geno_p1_dv[i]) && mv$geno_p1_dv[i] != given_sp) mv$geno_p1_dv[i] else NA_character_,
        if (has_geno_i && (mv$geno_adm_dv[i] || geno_contemp_hybrid_i) && !is.na(mv$geno_p2_dv[i]) && mv$geno_p2_dv[i] != given_sp) mv$geno_p2_dv[i] else NA_character_,
        if (!is.null(org_sig)) org_sig$hq_donor_hint[i] else NA_character_, if (morph_is_taxon && morph_sp != given_sp) morph_sp else NA_character_,
        if (sec_is_taxon && cda_sec_taxon != given_sp) cda_sec_taxon else NA_character_, if (!is.na(min_cong_tx_i) && min_cong_tx_i != given_sp) min_cong_tx_i else NA_character_,
        if (!is.na(nt_m_i) && nt_m_i != given_sp) nt_m_i else NA_character_, if (edaph_is_taxon && edaph_sp != given_sp) edaph_sp else NA_character_, nn_mahal_sp)))
      dcands <- dcands[dcands %in% bg_ctx$cohort_species & dcands != given_sp]; best_g <- NULL
      if (has_morph_i) for (dc in dcands) {
        ge <- hybrid_eval_fn(i, given_sp, dc, morph_sp, cda_prob, cda_sec_taxon, cda_sec, cda_marg, gmm_unc, edaph_sp, d_edaph, edaph_z, asym_i)
        if (isTRUE(ge$pass) && (is.null(best_g) || ge$score > best_g$score)) { best_g <- ge; best_g$p2 <- dc }
      }
      if (!is.null(best_g)) {
        hyb_cand_pass[k] <- TRUE; hyb_cand_p1[k] <- given_sp; hyb_cand_p2[k] <- best_g$p2; hyb_cand_d1_km[k] <- best_g$d1_km
        hyb_cand_d2_km[k] <- best_g$d2_km; hyb_cand_ddoy[k] <- best_g$ddoy_12; hyb_cand_t_ab[k] <- best_g$t_ab; hyb_cand_d2_perp[k] <- best_g$d2_perp
      } else if (geno_contemp_direct_i) {
        p1_g <- if (!is.na(mv$geno_p1_dv[i]) && .is_valid_packera_taxon_step07(mv$geno_p1_dv[i], bg_ctx$active_taxa)) mv$geno_p1_dv[i] else given_sp
        p2_g <- if (!is.na(mv$geno_p2_dv[i]) && .is_valid_packera_taxon_step07(mv$geno_p2_dv[i], bg_ctx$active_taxa) && mv$geno_p2_dv[i] != p1_g) mv$geno_p2_dv[i] else if (length(dcands) > 0L) dcands[1L] else NA_character_
        if (!is.na(p1_g) && !is.na(p2_g) && p1_g != p2_g) {
          hyb_cand_pass[k] <- TRUE; hyb_cand_p1[k] <- p1_g; hyb_cand_p2[k] <- p2_g; hyb_cand_d1_km[k] <- 0.0; hyb_cand_d2_km[k] <- 0.0
          hyb_cand_ddoy[k] <- if (is.finite(ddoy)) abs(ddoy) else 0.0; hyb_cand_t_ab[k] <- if (is.finite(geno_h_i)) geno_h_i else 0.5; hyb_cand_d2_perp[k] <- 0.0
        }
      }
    }
    symm_hyb_block <- hyb_cand_pass[k] && (geno_contemp_direct_i || mv$geno_adm_dv[i] || (is.finite(hyb_cand_t_ab[k]) && hyb_cand_t_ab[k] >= 0.32 && hyb_cand_t_ab[k] <= 0.68 && !(is.finite(madj$bf_pf) && madj$bf_pf >= 8.0)))
    glab_single_lobe_guard <- !is_intra && (given_sp == "Packera glabella") && !geno_uncontradicted_reassign && !exs_conflict_reassign &&
      !any_non_outline_supports_alt && (is.null(mv$n_conc_blk_dv) || !is.finite(mv$n_conc_blk_dv[i]) || mv$n_conc_blk_dv[i] < 2L)
    is_misid <- if (is_intra) {
      (exs_conflict_reassign && .is_valid_packera_taxon_step07(mv$exs_gold_tx_dv[i], bg_ctx$active_taxa) && (mv$exs_gold_tx_dv[i] != given_sp)) ||
        (geno_uncontradicted_reassign && !exs_supports_given && !is.na(geno_sp_i) && .is_valid_packera_taxon_step07(geno_sp_i, bg_ctx$active_taxa) && (geno_sp_i != given_sp))
    } else if (defer_hyb_formula_to_stage2 || glab_single_lobe_guard || (symm_hyb_block && !portal_lag_reassign && !(geno_uncontradicted_reassign && !exs_supports_given))) FALSE else {
      isTRUE(madj$pf_reassign_pass) || (!morph_shield_i && !morph_concordant_self && ((!is_taphonomic_plasticity && !is_crypt && ((outside_self_morph_95 && tier_authority_gate_ok && (both_alt_agree || morph_edaph_alt_agree || eff_triple_conflict || single_morph_reassign || morph_corrupt_cand)) || gold_bf_reassign)) || (type_control_reassign && !exs_supports_given) || (congener_osr_reassign && !exs_supports_given))) || portal_lag_reassign || (geno_uncontradicted_reassign && !exs_supports_given)
    }

    if (is_misid) {
      morph_allo_w <- (!morph_is_taxon || is.null(morph_sp) || !isTRUE(.eval_taxon_geo_plausibility_ctx(i, morph_sp, bg_ctx, is_intra)$plausible) || (morph_sp == given_sp && is_extralimital_st)); rank_pl <- NULL
      if (portal_lag_reassign) { portal_lag_flag[k] <- TRUE; portal_lag_gate[k] <- if (exs_conflict_reassign) "Gate1_Exsiccatae_Conflict" else if (extralimital_biogeo_reassign) "Gate3_Extralimital_Bioclimatic" else "Gate3_Ungeoref_Extralimital" }
      geno_prio_ov <- geno_uncontradicted_reassign && !is.na(geno_sp_i) && (geno_g1_direct || !morph_edaph_alt_agree || (!is.null(morph_sp) && morph_sp == geno_sp_i))
      raw_target_sp <- if (geno_prio_ov) geno_sp_i else if (exs_conflict_reassign) mv$exs_gold_tx_dv[i]
        else if (extralimital_biogeo_reassign || ungeoref_extralimital_reassign) {
          rank_pl <- .rank_sympatric_congeners_ctx(i, given_sp, morph_sp, cda_prob, cda_sec_taxon, cda_sec, edaph_sp, edaph_is_taxon, rf_sp, rf_is_taxon, rf_prob, min_cong_tx_i, nt_m_i, nt_e_i, te_z_i, geno_is_taxon, geno_sp_i, geno_prob_i, cl_ctx, bg_ctx, mv, TRUE)
          if (!is.null(rank_pl$best) && is.finite(rank_pl$max_score) && rank_pl$max_score >= 0.12) rank_pl$best else if (rf_is_taxon && rf_sp != given_sp && isTRUE(.eval_taxon_geo_plausibility_ctx(i, rf_sp, bg_ctx, is_intra)$plausible)) rf_sp else if (morph_is_taxon && !is.null(morph_sp) && morph_sp != given_sp && isTRUE(.eval_taxon_geo_plausibility_ctx(i, morph_sp, bg_ctx, is_intra)$plausible)) morph_sp else given_sp
        } else if (isTRUE(madj$pf_reassign_pass) && !is.na(madj$pf_target)) madj$pf_target
        else if (gold_bf_reassign && !is.na(sym_tx_i) && (!morph_plaus_i || sym_tx_i == morph_sp)) sym_tx_i
        else if (type_control_reassign && !is.null(type_control_target_sp)) type_control_target_sp else if (both_alt_agree && morph_is_taxon) morph_sp
        else if (congener_osr_reassign && !is.na(min_cong_tx_i)) min_cong_tx_i else if (gold_bf_reassign && !is.na(sym_tx_i)) sym_tx_i else if (geno_uncontradicted_reassign && !is.na(geno_sp_i)) geno_sp_i
        else if (morph_is_taxon && morph_sp != given_sp) morph_sp else if (edaph_is_taxon && edaph_sp != given_sp) edaph_sp else given_sp
      raw_geo <- .eval_taxon_geo_plausibility_ctx(i, raw_target_sp, bg_ctx, is_intra)
      geno_ex_geo <- geno_uncontradicted_reassign && !is.na(geno_sp_i) && (raw_target_sp == geno_sp_i) && is.finite(geno_prob_i) && (geno_prob_i >= 0.85)
      rg_note <- if (geno_ex_geo && !isTRUE(raw_geo$plausible)) sprintf(" [Disjunct Population Verified by Genomics (%.0f km from reference hull)]", ifelse(is.finite(raw_geo$dist_km), raw_geo$dist_km, 500.0)) else ""
      if (raw_target_sp != given_sp && !isTRUE(raw_geo$plausible) && !geno_ex_geo) {
        if (is.null(rank_pl)) rank_pl <- .rank_sympatric_congeners_ctx(i, given_sp, morph_sp, cda_prob, cda_sec_taxon, cda_sec, edaph_sp, edaph_is_taxon, rf_sp, rf_is_taxon, rf_prob, min_cong_tx_i, nt_m_i, nt_e_i, te_z_i, geno_is_taxon, geno_sp_i, geno_prob_i, cl_ctx, bg_ctx, mv, morph_allo_w)
        if (!is.null(rank_pl$best) && is.finite(rank_pl$max_score) && rank_pl$max_score >= 0.12 && (!is.finite(madj$bf_pf) || madj$bf_pf >= 10.0)) { rg_note <- sprintf(" [Range-Gated from allopatric %s (%.0f km outside range)]", raw_target_sp, ifelse(is.finite(raw_geo$dist_km), raw_geo$dist_km, 500.0)); raw_target_sp <- rank_pl$best } else raw_target_sp <- given_sp
      }
      target_sp <- raw_target_sp
      if (target_sp == given_sp) {
        portal_lag_flag[k] <- FALSE; portal_lag_gate[k] <- NA_character_
        set_k(k, "Ecophenotypic_Plasticity", given_sp, "MEDIUM", "Annotate_Taphonomic_Ecophenotype", sprintf("Stage 4 Plasticity (Allopatric Reassignment Blocked): Morphological outlier retained as %s because candidate congener lies outside documented geographic range", given_sp), "Variety / Ecotype", "Ecophenotypic_Plasticity"); next
      }
      p_note <- if (portal_lag_flag[k]) {
        sprintf(" [Portal Metadata Lag / Extralimital Audit: %s; identifiedBy=%s; loc=%s/%s; clim_z=%s; rf_given_p=%s%s%s]", portal_lag_gate[k],
                ifelse(!is.na(mv$id_by_dv[i]) && nzchar(trimws(mv$id_by_dv[i])), trimws(mv$id_by_dv[i]), "Unknown"),
                ifelse(nzchar(bg_ctx$state_vec_geo[i]), bg_ctx$state_vec_geo[i], "NA"), ifelse(nzchar(bg_ctx$cnty_raw_geo[i]), bg_ctx$cnty_raw_geo[i], "NA"),
                ifelse(is.finite(clim_z_i), sprintf("%.2f", clim_z_i), "NA"), ifelse(is.finite(rf_given_p_i), sprintf("%.3f", rf_given_p_i), "NA"),
                ifelse(exs_conflict_reassign, sprintf("; exsiccatae_gold=%s", mv$exs_gold_tx_dv[i]), ""),
                if (!is.null(rank_pl) && !is.null(rank_pl$peer_votes) && (target_sp %in% rank_pl$peer_votes$same_coll)) sprintf("; same-collector/deme peer=%s", target_sp) else "")
      } else ""
      r_msg <- if (geno_uncontradicted_reassign && target_sp == geno_sp_i) sprintf("Stage 1 Reassign (Independent Genomic Assignment): %s contradicted by %s genome (%s, posterior=%.2f, margin=%.2f); reassign to %s", given_sp, target_sp, ifelse(is.na(geno_tier_i), "Genomic", geno_tier_i), geno_prob_i, geno_marg_i, target_sp)
        else if (exs_conflict_reassign) sprintf("Stage 1 Reassign (Exsiccatae Portal Metadata Lag): %s conflicts with verified in-range Tier_1_Gold isoduplicate %s; reassign to %s", given_sp, target_sp, target_sp)
        else if (extralimital_biogeo_reassign || ungeoref_extralimital_reassign) sprintf("Stage 1 Reassign (Extralimital / Portal Metadata Lag Audit): %s fails USDA/NatureServe county range (status=%s) and bioclimatic/morphometric support; reassign to %s", given_sp, u_stat_i, target_sp)
        else if (congener_osr_reassign && target_sp == min_cong_tx_i) sprintf("Stage 1 Reassign (Open-Set Congener Match): %s deviates from %s baseline and falls inside the 90%% Mahalanobis ellipsoid of sympatric congener %s (min_congener_mahal_d2=%.2f); reassign to %s", given_sp, given_sp, target_sp, min_cong_d2_i, target_sp)
        else if (isTRUE(madj$pf_reassign_pass) && nzchar(madj$pf_reassign_reason) && target_sp == madj$pf_target) madj$pf_reassign_reason
        else if (gold_bf_reassign && !is.na(sym_tx_i) && target_sp == sym_tx_i) sprintf("Stage 1 Reassign (Gold-Baseline Sympatric Bayes Factor): %s sits inside the 95%% Gold ellipsoid of sympatric %s (gold_d2=%.2f, sympatric_BF=%.1f, pairwise_p=%.2f); reassign to %s", given_sp, target_sp, sym_d2_i, sym_bf_i, sym_pp_i, target_sp)
        else if (type_control_reassign && !is.null(type_control_target_sp) && target_sp == type_control_target_sp) sprintf("Stage 1 Reassign (Type-Baseline Concordance): %s deviates from recorded type control (type_mahal_d2=%s, type_edaphic_z=%s) and matches %s nomenclatural type baseline across >=2 modalities; reassign to %s", given_sp, ifelse(is.finite(tm_d2_i), sprintf("%.2f", tm_d2_i), "NA"), ifelse(is.finite(te_z_i), sprintf("%.2f", te_z_i), "NA"), target_sp, target_sp)
        else sprintf("Stage 1 Reassign: %s contradicted across modalities (consensus_conflict=%.2f); reassign to %s", given_sp, mv$p_conf_dv[i], target_sp)
      if (tier == "Tier_1_Gold" && !(geno_uncontradicted_reassign && geno_g1_direct && is.finite(geno_prob_i) && geno_prob_i >= 0.90)) {
        set_k(k, "Audit_Only_Gold_Conflict", given_sp, "CRITICAL", "Audit_Gold_Determination_Conflict", paste0("[Gold Authority Lock] ", r_msg, rg_note, p_note), "Valid_Species_Concept", "Audit_Only_Gold_Conflict"); next
      }
      set_k(k, "Misidentification_Severe", target_sp, if (tier == "Tier_1_Gold") "CRITICAL" else "HIGH", "Reassign_Determination", paste0(r_msg, rg_note, p_note), "Misidentification / Cryptic Species", "Misidentification_Reassign"); next
    }
    if (!is_intra && isTRUE(madj$gold_audit_conflict)) {
      set_k(k, "Audit_Only_Gold_Conflict", given_sp, "CRITICAL", "Audit_Gold_Determination_Conflict", madj$pf_reassign_reason, "Valid_Species_Concept", "Audit_Only_Gold_Conflict"); next
    }
    if (!is_intra && isTRUE(madj$ambiguous_exclude_pass) && !symm_hyb_block && !defer_hyb_formula_to_stage2) {
      set_k(k, "Misidentification_Ambiguous", sprintf("Packera sp. (Ambiguous; not %s)", given_sp), if (tier == "Tier_1_Gold") "CRITICAL" else "HIGH", "Exclude_Ambiguous_Misidentification", sprintf("Stage 1 Ambiguous Exclusion: Portal label %s refuted (P_pf=%.3f <= 0.05) inside sympatric congener union without unilateral single-target separation (BF_top=%s, blocks=%s); evicted from %s and held out of inbound routing", given_sp, madj$p_pf_g, ifelse(is.finite(madj$bf_pf), sprintf("%.1f", madj$bf_pf), "NA"), ifelse(isTRUE(madj$is_single_blk), "1/1", "multi"), given_sp), "Misidentification / Cryptic Species", "Misidentification_Exclude_Ambiguous"); next
    }

    res_bas_i <- if (g_cl > 1L && (cl_key_i %in% names(cl_ctx$cluster_resurrect_bas_map))) cl_ctx$cluster_resurrect_bas_map[[cl_key_i]] else if (bas_m_ok_i && is_het_bas_n_i && tolower(bas_m_i) == tolower(bas_n_i)) bas_m_i else if (bas_m_ok_i) bas_m_i else if (is_het_bas_n_i) bas_n_i else NA_character_
    res_bas_src_note <- if (!is.na(res_bas_i) && nzchar(res_bas_i)) {
      if (bas_m_ok_i && is_het_bas_n_i && tolower(bas_m_i) == tolower(res_bas_i) && tolower(bas_n_i) == tolower(res_bas_i)) " [Morph+Locus Classicus Niche Concordant Basionym]"
      else if (is_het_bas_n_i && tolower(bas_n_i) == tolower(res_bas_i) && (!bas_m_ok_i || tolower(bas_m_i) != tolower(res_bas_i))) sprintf(" [Locus Classicus Niche Basionym z=%.2f]", mv$nt_niche_bas_z_dv[i]) else ""
    } else ""

    if (is_intra) {
      cong_aud_note <- if (is.finite(min_cong_d2_i) && !is.na(min_cong_tx_i) && nzchar(min_cong_tx_i) && min_cong_d2_i <= mv$osr_chisq85_vec[i]) sprintf(" [Residual Congener Proximity Audit: min_congener_mahal_d2=%.2f toward %s]", min_cong_d2_i, min_cong_tx_i) else ""
      intra_eco_out <- !is_sensu_stricto_locked_i && (is_mo_flag || (is.finite(self_d2_eff) && self_d2_eff > stats::qchisq(0.975, df = self_df_i)))
      has_ep_in <- has_allochronic_barrier || has_edaphic_barrier || geno_gdi_cryptic_support_i
      cyto_v_in <- has_cytotype_barrier_i && (has_ep_in || (outside_self_morph_95 && morph_exceeds_chisq95_i && osr_cryptic_ok_i && cryptic_cluster_cohesion_pass[k]))
      in_m_ok <- is_tier1_pure_morph && ((is_mo_flag && (!has_cytotype_barrier_i || (outside_self_morph_95 && morph_exceeds_chisq95_i))) || ((g_cl > 1L && bf_val >= 6.0) && (!has_cytotype_barrier_i || (outside_self_morph_95 && morph_exceeds_chisq95_i))) || (geno_gdi_cryptic_support_i && outside_self_morph_95) || (cyto_v_in && outside_self_morph_95 && morph_exceeds_chisq95_i))
      n_in_m <- as.integer(in_m_ok) + as.integer(has_allochronic_barrier) + as.integer(has_edaphic_barrier) + as.integer(geno_gdi_cryptic_support_i || budding_corrob_ms) + as.integer(cyto_v_in)
      raw_in_c <- !is_sensu_stricto_locked_i && !is_taphonomic_plasticity && (cryptic_cluster_cohesion_pass[k] || geno_gdi_cryptic_support_i) && (osr_cryptic_ok_i || (geno_gdi_cryptic_support_i && !is.finite(mv$min_cong_d2_dv[i]))) && (!has_cytotype_barrier_i || (outside_self_morph_95 && morph_exceeds_chisq95_i)) && in_m_ok && (is_intra_morph_k || is.na(cda_prob) || cda_prob < 0.70 || geno_gdi_cryptic_support_i) && (has_ep_in || cyto_v_in) && (n_in_m >= 2L)
      is_cry_in <- raw_in_c && !geno_gdi_oversplit_i && !tier0_abstain_i
      has_ep_div <- (is_anth && abs(ddoy) >= tau_ecotype_i) || (d_edaph < 0.45) || (is.finite(edaph_z) && edaph_z > 2.0 && (n < 50L || cryptic_cluster_cohesion_pass[k])) || (!cryptic_non_clinal_pass[k] && is.finite(clinal_r2_i) && clinal_r2_i >= 0.60)
      obs_self_out_95_i <- is.finite(self_d2_eff) && (self_d2_eff > stats::qchisq(0.95, df = self_df_i))
      k1_bimod_pheno_i <- (g_cl == 1L) && !is_taphonomic_plasticity && raw_pheno_shift_i && is_mo_flag && is.finite(bimod_val_i) && (bimod_val_i > 2.0)
      is_sec_eco_i <- !is.null(mv$is_sec_eco_regime_dv) && isTRUE(mv$is_sec_eco_regime_dv[i])
      reg_key_i <- if (is_sec_eco_i && !is.null(mv$eco_reg_dv)) paste(given_sp, mv$eco_reg_dv[i], sep = "||") else ""
      sec_reg_pop_ok_i <- nzchar(reg_key_i) && !is.null(cl_ctx$sec_eco_cohesion_map) && isTRUE(cl_ctx$sec_eco_cohesion_map[[reg_key_i]])
      sec_reg_bas_i <- if (nzchar(reg_key_i) && !is.null(cl_ctx$sec_eco_basionym_map) && !is.null(cl_ctx$sec_eco_basionym_map[[reg_key_i]])) cl_ctx$sec_eco_basionym_map[[reg_key_i]] else NA_character_
      is_sec_eco_corrob_i <- is_sec_eco_i && (sec_reg_pop_ok_i || is_heterotypic_bas_match_i || (is_anth && abs(ddoy) >= tau_ecotype_i && (is_mo_flag || obs_self_out_95_i)))
      eco_reg_note_i <- if (is_sec_eco_i && !is.null(mv$eco_reg_dv) && nzchar(mv$eco_reg_dv[i])) sprintf(" [Step 05 Ecological Regime: %s]", mv$eco_reg_dv[i]) else ""
      disj_note_i <- if (is_disj_pass_i) sprintf(" [Allopatric Barrier Disjunction: %s (gap=%.0f km)]", bio_sec_i, ifelse(!is.null(mv$disj_gap_dv) && is.finite(mv$disj_gap_dv[i]), mv$disj_gap_dv[i], 250.0)) else ""
      if (is_cry_in) {
        p_c_n <- if (is_cluster_prop_gdi_only_i && is.finite(eff_gdi_i) && (eff_gdi_i > 0.70) && !tier0_abstain_i) sprintf(" [Candidate Member via Cluster-Propagated gdi=%.2f; confirm by targeted sequencing]", eff_gdi_i) else ""
        c_b_n <- if (has_cytotype_barrier_i) { bp <- .resolve_cytotype_barrier_pair(i, given_sp, g_cl, mv$cat_sheet_vec[i], mv$pid_cyto_dv[i], cyto_bar_lbl_attr, mv$sp_all_vec, mv$gmm_cl_dv, mv$voucher_ploidy_v, mv$taxon_cyto_str_v, mv$is_type_dv, mv$is_typ_morph_dv); sprintf(" [Postzygotic Heteroploid Barrier: cluster ploidy %s vs type-cluster %s]", bp$cl_lbl, bp$type_lbl) } else ""
        g_s <- if (is.finite(geno_gdi_i)) sprintf(", gdi=%.2f", geno_gdi_i) else ""
        if (!is.na(res_bas_i) && nzchar(res_bas_i)) { resurrection_basionym[k] <- res_bas_i; set_k(k, "Taxonomic_Resurrection_Candidate", sprintf("%s [Resurrect Basionym: %s]", given_sp, res_bas_i), if (tier == "Tier_1_Gold") "CRITICAL" else "HIGH", "Evaluate_Basionym_Resurrection", paste0(sprintf("Stage 3 Basionym Resurrection Candidate: Congruent Basal_Rosette outlier lineage (K%d) matches heterotypic type %s with evolutionary barrier (delta_DOY=%.1fd, tau=%.1fd, D_edaph=%.2f%s)", g_cl, res_bas_i, ddoy, tau_cryptic_i, d_edaph, g_s), res_bas_src_note, c_b_n, p_c_n), "Misidentification / Cryptic Species", "Putative_Cryptic_Species") }
        else set_k(k, "Putative_Cryptic_Species", sprintf("%s (Putative Cryptic Lineage K%d)", given_sp, g_cl), if (tier == "Tier_1_Gold") "CRITICAL" else "HIGH", "Flag_Putative_Cryptic_Species", paste0(sprintf("Congruent Basal_Rosette morphometric outlier + evolutionary barrier (delta_DOY=%.1fd, tau=%.1fd, D_edaph=%.2f%s)", ddoy, tau_cryptic_i, d_edaph, g_s), c_b_n, p_c_n), "Misidentification / Cryptic Species", "Putative_Cryptic_Species")
        next
      } else if (geno_gdi_oversplit_i && raw_in_c) {
        ot_in <- if (is_cluster_prop_gdi_only_i) sprintf("[Cluster Coalescent Oversplit Block: propagated gdi=%.2f]", eff_gdi_i) else sprintf("[Coalescent Oversplit Block: gdi=%.2f < 0.20]", eff_gdi_i)
        if (has_cytotype_barrier_i) { sc <- .build_stage4_cytotype_decision(given_sp, raw_sp, g_cl, sprintf("Stage 4 Intraspecific Cytotype %s: Conspecific coalescent support retains %s at subspecific rank", ot_in, given_sp)); set_k(k, sc$status, sc$rec, sc$prio, sc$act, sc$rat, sc$broad, sc$sub); next }
        else if (is_sec_eco_corrob_i || is_disj_pass_i) { set_k(k, "Subspecies_Ecotype", if (is_disj_pass_i) sprintf("%s var. %s", given_sp, tolower(gsub("_", "-", bio_sec_i))) else if (g_cl > 1L) sprintf("%s var. morphotype_K%d", given_sp, g_cl) else paste0(given_sp, " var. ecotype"), "MEDIUM", "Accept_Subspecific_Treatment", paste0(sprintf("Stage 4 Ecotype %s: Cohesive ecological/biogeographic divergence retained at subspecific rank", ot_in), eco_reg_note_i, disj_note_i), "Variety / Ecotype", "Subspecies_Ecotype"); next }
        else if (is_taphonomic_plasticity || intra_eco_out || g_cl > 1L) { set_k(k, "Ecophenotypic_Plasticity", given_sp, "MEDIUM", "Annotate_Taphonomic_Ecophenotype", paste0(sprintf("Stage 4 Plasticity %s: Conspecific coalescent support retains %s within intraspecific envelope", ot_in, given_sp), cong_aud_note), "Variety / Ecotype", "Ecophenotypic_Plasticity"); next }
        else { set_k(k, "Species_Confirmed", given_sp, "RESOLVED", "Accept_Current_Determination", sprintf("Stage 5 Confirmed %s: Conspecific coalescent support retains %s", ot_in, given_sp), "Confirmed Species", "Confirmed_Species"); next }
      } else if (!is_tier1_pure_morph && is_mo_flag && !morph_concordant_self && (d_edaph < 0.30 || (is.finite(edaph_z) && edaph_z > 2.5))) {
        set_k(k, "Ecophenotypic_Plasticity", given_sp, "MEDIUM", "Annotate_Taphonomic_Ecophenotype", paste0("Cauline_Only_Fallback morphology with multimodal discordance retained within Ecophenotypic_Plasticity envelope", cong_aud_note), "Variety / Ecotype", "Ecophenotypic_Plasticity"); next
      } else if (has_cytotype_barrier_i && !is_sensu_stricto_locked_i) {
        br_c <- if (g_cl > 1L && has_ep_div) paste0(sprintf("Secondary GMM morphotype (K%d) with cytotype barrier and edaphic/phenological divergence (delta_DOY=%.1fd, pH=%s, Sand=%s)", g_cl, ddoy, ph_str, sand_str), if (is_heterotypic_bas_match_i) sprintf(" [Available Heterotypic Basionym: %s]", bas_i) else "", if (!cryptic_non_clinal_pass[k] && is.finite(clinal_r2_i) && clinal_r2_i >= 0.60) sprintf(" [Allopatric Spatial Cline R2=%.2f; Chambers & Hillis 2020]", clinal_r2_i) else "")
          else sprintf("Stage 4 Intraspecific Cytotype Differentiation: Morphologically overlapping or non-disjunct heteroploid cluster (GMM K%d, edaphic_z=%s) retained at subspecific rank", max(1L, g_cl), ifelse(is.finite(edaph_z), sprintf("%.2f", edaph_z), "NA"))
        sc <- .build_stage4_cytotype_decision(given_sp, raw_sp, g_cl, br_c); set_k(k, sc$status, sc$rec, sc$prio, sc$act, sc$rat, sc$broad, sc$sub); next
      } else if (!is_sensu_stricto_locked_i && ((g_cl > 1L) || (pheno_unimodal_blocked_i && is_mo_flag) || k1_bimod_pheno_i || is_sec_eco_corrob_i || is_disj_pass_i) && !tier0_abstain_i) {
        if (has_ep_div || is_sec_eco_corrob_i || is_disj_pass_i) {
          use_pheno_in <- !is_sec_eco_corrob_i && !is_disj_pass_i && (pheno_unimodal_blocked_i || k1_bimod_pheno_i); st_eco_in <- if (use_pheno_in) "Phenological_Ecotype" else "Subspecies_Ecotype"
          bm_note_in <- if (pheno_unimodal_blocked_i) sprintf(" [Unimodal Allochronic Cline: delta_BIC<=2.0 (%.2f)]", bimod_val_i) else if (use_pheno_in && is.finite(bimod_val_i) && bimod_val_i > 2.0) sprintf(" [Bimodal Allochronic Shift: delta_BIC=%.2f]", bimod_val_i) else ""
          eff_bas_in <- if (is_heterotypic_bas_match_i && !is.na(bas_i) && nzchar(bas_i)) bas_i else sec_reg_bas_i
          rec_eco_in <- if (is_disj_pass_i) sprintf("%s var. %s", given_sp, tolower(gsub("_", "-", bio_sec_i))) else if (g_cl > 1L) sprintf("%s var. morphotype_K%d", given_sp, g_cl) else paste0(given_sp, " var. ecotype")
          set_k(k, st_eco_in, rec_eco_in, "MEDIUM", "Accept_Subspecific_Treatment", paste0(sprintf("Intraspecific ecotype/morphotype (K%d) with cohesive edaphic/phenological divergence (delta_DOY=%.1fd, pH=%s, Sand=%s)", g_cl, ddoy, ph_str, sand_str), eco_reg_note_i, disj_note_i, if (!is.na(eff_bas_in) && nzchar(eff_bas_in)) sprintf(" [Available Heterotypic Basionym: %s]", eff_bas_in) else "", bm_note_in, if (!cryptic_non_clinal_pass[k] && is.finite(clinal_r2_i) && clinal_r2_i >= 0.60) sprintf(" [Allopatric Spatial Cline R2=%.2f; Chambers & Hillis 2020]", clinal_r2_i) else ""), "Variety / Ecotype", "Subspecies_Ecotype"); next
        } else if (g_cl > 1L && !cryptic_cluster_cohesion_pass[k] && (!is.finite(edaph_z) || edaph_z <= 2.5) && (!is_anth || abs(ddoy) < tau_cryptic_i)) {
          if (is_taphonomic_plasticity || intra_eco_out) set_k(k, "Ecophenotypic_Plasticity", given_sp, "MEDIUM", "Annotate_Taphonomic_Ecophenotype", paste0(sprintf("Stage 4 Plasticity: Secondary shape mode (GMM K%d) within %s ecological/phenological envelope (edaphic_z=%s)", g_cl, given_sp, ifelse(is.finite(edaph_z), sprintf("%.2f", edaph_z), "NA")), cong_aud_note), "Variety / Ecotype", "Ecophenotypic_Plasticity")
          else set_k(k, "Species_Confirmed", given_sp, "RESOLVED", "Accept_Current_Determination", sprintf("Stage 5 Confirmed: Secondary unweighted shape mode (GMM K%d) within %s ecological and phenological niche (continuous intraspecific foliar polymorphism / heteroblasty)", g_cl, given_sp), "Confirmed Species", "Confirmed_Species")
          next
        }
      }
      if (intra_eco_out) {
        set_k(k, "Ecophenotypic_Plasticity", given_sp, "MEDIUM", "Annotate_Taphonomic_Ecophenotype", paste0(sprintf("Stage 4 Plasticity: Morphometric outlier retained within %s intraspecific envelope (GMM K%d, self_d2=%s, edaphic_z=%s)", given_sp, g_cl, ifelse(is.finite(self_d2_eff), sprintf("%.2f", self_d2_eff), "NA"), ifelse(is.finite(edaph_z), sprintf("%.2f", edaph_z), "NA")), cong_aud_note), "Variety / Ecotype", "Ecophenotypic_Plasticity"); next
      }
    }

    has_infra <- grepl("(^|[^A-Za-z0-9_])(var\\.|subsp\\.|ssp\\.)[[:space:]]+[a-z-]+", raw_sp, ignore.case = TRUE)
    obs_self_out_95_ms <- is.finite(self_d2_eff) && (self_d2_eff > stats::qchisq(0.95, df = self_df_i))
    k1_bimod_pheno_ms <- (g_cl == 1L) && !is_taphonomic_plasticity && raw_pheno_shift_i && is_mo_flag && is.finite(bimod_val_i) && (bimod_val_i > 2.0)
    is_sec_eco_ms <- !is.null(mv$is_sec_eco_regime_dv) && isTRUE(mv$is_sec_eco_regime_dv[i])
    reg_key_ms <- if (is_sec_eco_ms && !is.null(mv$eco_reg_dv)) paste(given_sp, mv$eco_reg_dv[i], sep = "||") else ""
    is_sec_eco_corrob_ms <- is_sec_eco_ms && ((nzchar(reg_key_ms) && !is.null(cl_ctx$sec_eco_cohesion_map) && isTRUE(cl_ctx$sec_eco_cohesion_map[[reg_key_ms]])) || is_heterotypic_bas_match_i || (is_anth && abs(ddoy) >= tau_ecotype_i && (is_mo_flag || obs_self_out_95_ms)))
    is_pheno_eco_ms <- !is_taphonomic_plasticity && ((pheno_unimodal_blocked_i && (g_cl > 1L || is_mo_flag)) || k1_bimod_pheno_ms)
    is_cohesive_ecotype <- !is_sensu_stricto_locked_i && !is_crypt && !tier0_abstain_i && (is_sec_eco_corrob_ms || is_pheno_eco_ms || ((g_cl > 1L) && (obs_self_out_95_ms || is_mo_flag || (!cryptic_non_clinal_pass[k] && is.finite(clinal_r2_i) && clinal_r2_i >= 0.60)) && ((is.finite(edaph_z) && edaph_z > 2.0) || (is_anth && abs(ddoy) >= tau_ecotype_i) || (!cryptic_non_clinal_pass[k] && is.finite(clinal_r2_i) && clinal_r2_i >= 0.60))))
    if (is_crypt && !hyb_cand_pass[k]) {
      pn_m <- if (is_cluster_prop_gdi_only_i && is.finite(eff_gdi_i) && (eff_gdi_i > 0.70) && !tier0_abstain_i) sprintf(" [Candidate Member via Cluster-Propagated gdi=%.2f; confirm by targeted sequencing]", eff_gdi_i) else ""
      cn_m <- if (has_cytotype_barrier_i) { bp <- .resolve_cytotype_barrier_pair(i, given_sp, g_cl, mv$cat_sheet_vec[i], mv$pid_cyto_dv[i], cyto_bar_lbl_attr, mv$sp_all_vec, mv$gmm_cl_dv, mv$voucher_ploidy_v, mv$taxon_cyto_str_v, mv$is_type_dv, mv$is_typ_morph_dv); sprintf(" [Postzygotic Heteroploid Barrier: cluster ploidy %s vs type-cluster %s]", bp$cl_lbl, bp$type_lbl) } else ""
      gs <- if (is.finite(geno_gdi_i)) sprintf(", gdi=%.2f", geno_gdi_i) else ""
      if (!is.na(res_bas_i) && nzchar(res_bas_i)) { resurrection_basionym[k] <- res_bas_i; set_k(k, "Taxonomic_Resurrection_Candidate", sprintf("%s [Resurrect Basionym: %s]", given_sp, res_bas_i), if (tier == "Tier_1_Gold") "CRITICAL" else "HIGH", "Evaluate_Basionym_Resurrection", paste0(sprintf("Stage 3 Basionym Resurrection Candidate (Padial et al. 2010): Basal_Rosette outlier lineage (K%d) matches heterotypic type %s (CDA_p=%.2f) + barrier (|delta_DOY|=%.1fd >= %.1fd, D_edaph=%.2f%s)", g_cl, res_bas_i, ifelse(is.na(cda_prob), 0.45, cda_prob), abs(ddoy), tau_cryptic_i, d_edaph, gs), res_bas_src_note, cn_m, pn_m), "Misidentification / Cryptic Species", "Putative_Cryptic_Species") }
      else set_k(k, "Putative_Cryptic_Species", sprintf("%s (Putative Cryptic Lineage K%d)", given_sp, g_cl), if (tier == "Tier_1_Gold") "CRITICAL" else "HIGH", "Flag_Putative_Cryptic_Species", paste0(sprintf("Stage 3 Cryptic Congruence (Padial et al. 2010): Basal_Rosette outlier unassigned to known taxa (CDA_p=%.2f) + barrier (|delta_DOY|=%.1fd >= %.1fd, D_edaph=%.2f%s)", ifelse(is.na(cda_prob), 0.45, cda_prob), abs(ddoy), tau_cryptic_i, d_edaph, gs), cn_m, pn_m), "Misidentification / Cryptic Species", "Putative_Cryptic_Species")
    } else if (has_cytotype_barrier_i && !is_sensu_stricto_locked_i && !hyb_cand_pass[k]) {
      br <- if (cryptic_oversplit_blocked_i) sprintf("Stage 4 Intraspecific Cytotype %s: Conspecific coalescent support retains %s at subspecific rank", if (is_cluster_prop_gdi_only_i) sprintf("[Cluster Coalescent Oversplit Block: propagated gdi=%.2f]", eff_gdi_i) else sprintf("[Coalescent Oversplit Block: gdi=%.2f < 0.20]", eff_gdi_i), given_sp) else sprintf("Stage 4 Intraspecific Cytotype Differentiation: Morphologically overlapping or non-disjunct heteroploid cluster (GMM K%d, D_edaph=%.2f, delta_DOY=%.1fd)", max(1L, g_cl), d_edaph, ddoy)
      sc <- .build_stage4_cytotype_decision(given_sp, raw_sp, g_cl, br); set_k(k, sc$status, sc$rec, sc$prio, sc$act, sc$rat, sc$broad, sc$sub)
    } else if (cryptic_oversplit_blocked_i && !hyb_cand_pass[k]) {
      ot <- if (is_cluster_prop_gdi_only_i) sprintf("[Cluster Coalescent Oversplit Block: propagated gdi=%.2f]", eff_gdi_i) else sprintf("[Coalescent Oversplit Block: gdi=%.2f < 0.20]", eff_gdi_i)
      if (is_sec_eco_corrob_ms) set_k(k, "Subspecies_Ecotype", if (g_cl > 1L) sprintf("%s var. morphotype_K%d", given_sp, g_cl) else paste0(given_sp, " var. ecotype"), "LOW", "Accept_Subspecific_Treatment", sprintf("Stage 4 Ecotype %s: Cohesive ecological regime (%s) retained at subspecific rank", ot, mv$eco_reg_dv[i]), "Variety / Ecotype", "Subspecies_Ecotype")
      else if (is_taphonomic_plasticity || is_mo_flag || g_cl > 1L) set_k(k, "Ecophenotypic_Plasticity", given_sp, "MEDIUM", "Annotate_Taphonomic_Ecophenotype", sprintf("Stage 4 Plasticity %s: Conspecific coalescent support retains %s within intraspecific envelope", ot, given_sp), "Variety / Ecotype", "Ecophenotypic_Plasticity")
      else set_k(k, "Species_Confirmed", given_sp, "RESOLVED", "Accept_Current_Determination", sprintf("Stage 5 Confirmed %s: Conspecific coalescent support retains %s", ot, given_sp), "Confirmed Species", "Confirmed_Species")
    } else if (is_cohesive_ecotype && !hyb_cand_pass[k]) {
      ilbl <- if (has_infra) { mi <- regmatches(raw_sp, regexpr("(var\\.|subsp\\.|ssp\\.)[[:space:]]+[A-Za-z-]+", raw_sp, ignore.case = TRUE)); if (length(mi) > 0L && nzchar(mi[1L])) paste(given_sp, tolower(mi[1L])) else paste0(given_sp, " var. ecotype") } else if (g_cl > 1L) sprintf("%s var. morphotype_K%d", given_sp, g_cl) else paste0(given_sp, " var. ecotype")
      use_ph_ms <- is_pheno_eco_ms && !has_infra && !is_sec_eco_corrob_ms && !(g_cl > 1L && !pheno_unimodal_blocked_i); st_eco_ms <- if (use_ph_ms) "Phenological_Ecotype" else "Subspecies_Ecotype"
      bm_note_ms <- if (pheno_unimodal_blocked_i) sprintf(" [Unimodal Allochronic Cline: delta_BIC<=2.0 (%.2f)]", bimod_val_i) else if (use_ph_ms && is.finite(bimod_val_i) && bimod_val_i > 2.0) sprintf(" [Bimodal Allochronic Shift: delta_BIC=%.2f]", bimod_val_i) else ""
      eco_note_ms <- if (is_sec_eco_ms && !is.null(mv$eco_reg_dv) && nzchar(mv$eco_reg_dv[i])) sprintf(" [Step 05 Ecological Regime: %s]", mv$eco_reg_dv[i]) else ""
      set_k(k, st_eco_ms, ilbl, "LOW", "Accept_Subspecific_Treatment", paste0(sprintf("Stage 4 Ecotype: Cohesive intraspecific lineage (GMM K%d, D_edaph=%.2f, delta_DOY=%.1fd, tau=%.1fd)", g_cl, d_edaph, ddoy, tau_ecotype_i), eco_note_ms, bm_note_ms, if (!cryptic_non_clinal_pass[k] && is.finite(clinal_r2_i) && clinal_r2_i >= 0.60) sprintf(" [Allopatric Spatial Cline R2=%.2f; Chambers & Hillis 2020]", clinal_r2_i) else ""), "Variety / Ecotype", "Subspecies_Ecotype")
    } else if ((!is_sensu_stricto_locked_i && !is_cohesive_ecotype && !is_crypt && (is_taphonomic_plasticity || is_mo_flag)) || hyb_cand_pass[k]) {
      dp <- if (is.finite(doy) && is.finite(sp_q75_doy) && doy >= sp_q75_doy) sprintf("DOY %.0f >= Q75 %.0f", doy, sp_q75_doy) else sprintf("DOY %s, Q75 %s", ifelse(is.finite(doy), sprintf("%.0f", doy), "NA"), ifelse(is.finite(sp_q75_doy), sprintf("%.0f", sp_q75_doy), "NA"))
      set_k(k, "Ecophenotypic_Plasticity", given_sp, "MEDIUM", "Annotate_Taphonomic_Ecophenotype", sprintf("Stage 4 Plasticity: Within-envelope taphonomic/ontogenetic variation (%s, edaphic_z=%s, pH=%s, Sand=%s)", dp, ifelse(is.finite(edaph_z_i), sprintf("%.2f", edaph_z_i), "NA"), ph_str, sand_str), "Variety / Ecotype", "Ecophenotypic_Plasticity")
    } else set_k(k, "Species_Confirmed", given_sp, "RESOLVED", "Accept_Current_Determination", "Stage 5 Confirmed: Concordant across available morphological, reproductive phenological, and edaphic streams", "Confirmed Species", "Confirmed_Species")
  }
  list(status_calls = status_calls, rec_taxa = rec_taxa, triage_prios = triage_prios, triage_acts = triage_acts, rationales = rationales,
       treat_broad = treat_broad, treat_sub = treat_sub, cryptic_cluster_cohesion_pass = cryptic_cluster_cohesion_pass,
       cryptic_non_clinal_pass = cryptic_non_clinal_pass, resurrection_basionym = resurrection_basionym, hyb_cand_pass = hyb_cand_pass,
       hyb_cand_p1 = hyb_cand_p1, hyb_cand_p2 = hyb_cand_p2, hyb_cand_d1_km = hyb_cand_d1_km, hyb_cand_d2_km = hyb_cand_d2_km,
       hyb_cand_ddoy = hyb_cand_ddoy, hyb_cand_t_ab = hyb_cand_t_ab, hyb_cand_d2_perp = hyb_cand_d2_perp,
       portal_lag_flag = portal_lag_flag, portal_lag_gate = portal_lag_gate, is_marginal_ext_v = is_marginal_ext_v,
       outside_self_morph_95 = outside_self_95_v, tier_authority_gate_ok = tier_auth_ok_v)
  }
  nw <- if (n >= 256L && exists("packera_mclapply", mode = "function") && exists("resolve_packera_workers", mode = "function")) resolve_packera_workers(64L, as.integer(ceiling(n / 128.0))) else 1L
  if (nw <= 1L) return(eval_chunk(seq_len(n)))
  chunks <- parallel::splitIndices(n, nw); parts <- packera_mclapply(chunks, eval_chunk, mc.cores = length(chunks))
  stats::setNames(lapply(names(parts[[1L]]), function(nm) unlist(lapply(parts, `[[`, nm), use.names = FALSE)), names(parts[[1L]]))
}
