if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/synthesis/triage/step07_misid_adjudication_utils.R
# Prior-free two-tier misID adjudication, Chew-Hotelling finite-sample OSR,
# multi-collector local deme ecotype shield, asymmetric out-of-range odds,
# unsequenced intergrade quarantine, and mixed-mount whole-sheet quarantine.
# Pure POSIX ERE compliant.
# ==============================================================================

.step07_chew_cut_r <- function(q = 0.95, p_dim = 3L, n_eff = 30.0, div_pred = TRUE) {
  if (exists(".chew_hotelling_d2_cut_r", mode = "function")) {
    return(.chew_hotelling_d2_cut_r(q = q, p_dim = p_dim, n_eff = n_eff, div_pred = div_pred))
  }
  p_v <- max(1.0, as.numeric(p_dim))
  ne_u <- if (is.finite(n_eff) && as.numeric(n_eff) > (p_v + 2.0)) as.numeric(n_eff) else (p_v + 2.0)
  nu_d <- max(1.0, ne_u - p_v)
  raw_c <- ((ne_u + 1.0) * (ne_u - 1.0) * p_v / (ne_u * nu_d)) * stats::qf(as.numeric(q), df1 = p_v, df2 = nu_d)
  if (isTRUE(div_pred)) raw_c / ((ne_u + 1.0) / ne_u) else raw_c
}

.norm_collector_surname_step07 <- function(rec_vec, id_vec) {
  n <- max(length(rec_vec), length(id_vec))
  out <- rep("", n)
  for (i in seq_len(n)) {
    raw_s <- if (i <= length(rec_vec) && !is.na(rec_vec[i]) && nzchar(trimws(as.character(rec_vec[i])))) trimws(as.character(rec_vec[i]))
      else if (i <= length(id_vec) && !is.na(id_vec[i]) && nzchar(trimws(as.character(id_vec[i])))) trimws(as.character(id_vec[i]))
      else ""
    if (!nzchar(raw_s)) next
    low <- tolower(sub("[;|&].*$", "", raw_s))
    low <- gsub("[^a-z,[:space:]-]", " ", low)
    low <- trimws(gsub("[[:space:]]+", " ", low))
    if (!nzchar(low) || low %in% c("unknown", "na", "none", "anonymous", "s n", "sn")) next
    if (grepl(",", low, fixed = TRUE)) {
      tok <- trimws(sub(",.*$", "", low))
    } else {
      pts <- strsplit(low, " ", fixed = TRUE)[[1L]]
      pts <- pts[nchar(pts) >= 2L]
      tok <- if (length(pts) > 0L) pts[length(pts)] else low
    }
    if (nchar(tok) >= 2L) out[i] <- tok
  }
  out
}

build_step07_misid_adjudication_context <- function(df, mv, bg_ctx, is_intra = FALSE) {
  n <- if (is.data.frame(df)) nrow(df) else 0L
  if (n == 0L) {
    return(list(deme_shield = logical(0), dist_to_given_gold_km = numeric(0), n_deme_75km = integer(0), n_coll_75km = integer(0), neff_by_tx = numeric(0)))
  }
  sp_v <- as.character(mv$sp_all_vec); lat_v <- bg_ctx$lat_vec_geo; lon_v <- bg_ctx$lon_vec_geo
  has_ll <- is.finite(lat_v) & is.finite(lon_v)
  tier_v <- if (!is.null(mv$tier_dv)) as.character(mv$tier_dv) else rep("Tier_3_Bronze", n)
  is_reass_v <- if (!is.null(mv$is_reass_in_dv)) as.logical(mv$is_reass_in_dv) else rep(FALSE, n)
  is_reass_v[is.na(is_reass_v)] <- FALSE
  is_reass_v <- is_reass_v | (!is.na(tier_v) & tolower(trimws(tier_v)) == "reassigned_passive")
  is_oor_v <- mv$usda_stat_dv %in% c("out_of_range", "natureserve_exotic_or_waif")
  is_gold_ref <- (mv$is_type_dv | (!is.na(tier_v) & tier_v %in% c("Tier_0_Type_Anchor", "Tier_1_Gold"))) & !is_reass_v & !(is_oor_v & !mv$is_type_dv)

  # 1. Per-taxon effective sample size & distance to nearest verified Gold/Type anchor
  dist_gold_km <- rep(NA_real_, n)
  neff_by_tx <- stats::setNames(numeric(0), character(0))
  u_sp <- unique(sp_v[!is.na(sp_v) & nzchar(sp_v) & sp_v != "Unknown"])
  for (tx in u_sp) {
    ix_tx <- which(sp_v == tx)
    ne_vals <- if (!is.null(mv$self_neff_dv)) mv$self_neff_dv[ix_tx] else NA_real_
    ne_vals <- ne_vals[is.finite(ne_vals) & ne_vals >= 2.0]
    neff_by_tx[[tx]] <- if (length(ne_vals) > 0L) stats::median(ne_vals) else max(4.0, as.numeric(sum(is_gold_ref[ix_tx]) + sum(mv$anchor_all[ix_tx])))
    g_ll <- ix_tx[is_gold_ref[ix_tx] & has_ll[ix_tx]]
    t_ll <- ix_tx[has_ll[ix_tx]]
    if (length(g_ll) > 0L && length(t_ll) > 0L) {
      g_u <- g_ll[!duplicated(paste(round(lat_v[g_ll], 4), round(lon_v[g_ll], 4), sep = "_"))]
      for (ri in t_ll) {
        d_k <- .haversine_km_step07(lat_v[ri], lon_v[ri], lat_v[g_u], lon_v[g_u])
        if (any(is.finite(d_k))) dist_gold_km[ri] <- min(d_k, na.rm = TRUE)
      }
    }
  }

  # 2. Multi-collector local deme ecotype shield (n >= 4 within 75 km on matching substrate/ecoregion, >= 2 collectors, retaining non-foliar G organs or G1/G2 DNA)
  deme_shield <- rep(FALSE, n); n_deme_75 <- integer(n); n_coll_75 <- integer(n)
  rec_v <- if (!is.null(mv$rec_by_dv)) mv$rec_by_dv else if ("recordedBy" %in% names(df)) as.character(df$recordedBy) else rep(NA_character_, n)
  coll_surn <- .norm_collector_surname_step07(rec_v, mv$id_by_dv)
  rg_v <- if ("regional_group" %in% names(df)) tolower(trimws(ifelse(is.na(df$regional_group), "", as.character(df$regional_group)))) else rep("", n)
  rg_v[rg_v %in% c("na", "unknown", "unassigned")] <- ""
  lith_v <- if ("sgmc_lithology_class" %in% names(df)) tolower(trimws(ifelse(is.na(df$sgmc_lithology_class), "", as.character(df$sgmc_lithology_class)))) else rep("", n)
  lith_v[lith_v %in% c("na", "unknown", "unknown_lithology")] <- ""
  ph_v <- mv$ph_num_all
  ret_nf_v <- if (!is.null(mv$retains_non_foliar_dv)) as.logical(mv$retains_non_foliar_dv) else rep(FALSE, n)
  ret_nf_v[is.na(ret_nf_v)] <- FALSE
  g12_for_given <- mv$has_geno_dv & !is.na(mv$geno_pred_dv) & (mv$geno_pred_dv == sp_v) &
    !is.na(mv$geno_tier_dv) & (mv$geno_tier_dv %in% c("G1_Direct_Voucher", "G1_Exsiccatae_Isoduplicate", "G2_Population_Voucher_Proxy"))

  bf_v_ctx <- if (!is.null(mv$bf_pf_dv) && length(mv$bf_pf_dv) == n) mv$bf_pf_dv else if (!is.null(mv$sym_bf_dv) && length(mv$sym_bf_dv) == n) mv$sym_bf_dv else rep(NA_real_, n)
  ppf_v_ctx <- if (!is.null(mv$p_pf_given_dv) && length(mv$p_pf_given_dv) == n) mv$p_pf_given_dv else if (!is.null(mv$cda_given_p_dv) && length(mv$cda_given_p_dv) == n) mv$cda_given_p_dv else rep(NA_real_, n)
  mo_v_ctx <- if (!is.null(mv$mo_flag_dv) && length(mv$mo_flag_dv) == n) as.logical(mv$mo_flag_dv) else rep(FALSE, n)
  mi_v_ctx <- if (!is.null(mv$misid_flag_dv) && length(mv$misid_flag_dv) == n) as.logical(mv$misid_flag_dv) else rep(FALSE, n)
  is_div_v <- (is.finite(bf_v_ctx) & bf_v_ctx >= 4.0) | (is.finite(ppf_v_ctx) & ppf_v_ctx <= 0.15) | (!is.na(mo_v_ctx) & mo_v_ctx) | (!is.na(mi_v_ctx) & mi_v_ctx)
  is_div_v[is.na(is_div_v)] <- FALSE

  for (tx in u_sp) {
    ix_div <- which(sp_v == tx & has_ll & !is_reass_v & is_div_v)
    if (length(ix_div) < 4L) next
    for (ri in ix_div) {
      d_km <- .haversine_km_step07(lat_v[ri], lon_v[ri], lat_v[ix_div], lon_v[ix_div])
      near_i <- ix_div[is.finite(d_km) & d_km <= 75.0]
      if (length(near_i) < 4L) next
      # Match substrate/ecoregion when populated on both vouchers
      if (nzchar(rg_v[ri])) near_i <- near_i[!nzchar(rg_v[near_i]) | (rg_v[near_i] == rg_v[ri])]
      if (nzchar(lith_v[ri]) && length(near_i) >= 4L) near_i <- near_i[!nzchar(lith_v[near_i]) | (lith_v[near_i] == lith_v[ri])]
      if (is.finite(ph_v[ri]) && length(near_i) >= 4L) near_i <- near_i[!is.finite(ph_v[near_i]) | (abs(ph_v[near_i] - ph_v[ri]) <= 1.25)]
      u_cats <- unique(mv$cat_sheet_vec[near_i])
      n_d <- length(u_cats)
      n_deme_75[ri] <- n_d
      if (n_d < 4L) next
      c_s <- unique(coll_surn[near_i][nzchar(coll_surn[near_i])])
      n_c <- length(c_s)
      n_coll_75[ri] <- n_c
      if (n_c < 2L) next
      has_dna_sup <- any(g12_for_given[near_i])
      has_nf_sup <- isTRUE(ret_nf_v[ri])
      if (has_dna_sup || has_nf_sup) deme_shield[ri] <- TRUE
    }
  }
  list(deme_shield = deme_shield, dist_to_given_gold_km = dist_gold_km, n_deme_75km = n_deme_75, n_coll_75km = n_coll_75, neff_by_tx = neff_by_tx)
}

eval_step07_misid_adjudication_row <- function(
  i, mv, bg_ctx, misid_ctx, is_intra, given_sp, det_t, morph_sp, cda_prob, eff_cda_prob, cda_marg,
  rf_sp, rf_prob, edaph_z, has_obs_edaph_i, min_cong_tx_i, min_cong_d2_i, osr_df_i,
  sym_tx_i, sym_bf_i, sym_pp_i, sym_d2_i, sym_in_95_i, self_d2_eff, self_df_i,
  is_type_specimen_i, is_extralimital_st, is_sensu_stricto_locked_i, exs_supports_given,
  exs_supports_alt, geno_supports_given, sec_organ_supports_given, vestiture_supports_given,
  any_non_outline_supports_alt, ok_bas_m_i
) {
  neff_self <- if (!is.null(mv$self_neff_dv) && is.finite(mv$self_neff_dv[i]) && mv$self_neff_dv[i] >= 2.0) mv$self_neff_dv[i]
    else if (!is.null(misid_ctx$neff_by_tx) && (given_sp %in% names(misid_ctx$neff_by_tx))) as.numeric(misid_ctx$neff_by_tx[[given_sp]])
    else max(as.numeric(self_df_i) + 4.0, 20.0)
  chew_self_95 <- .step07_chew_cut_r(0.95, self_df_i, neff_self, div_pred = TRUE)
  chew_self_75 <- .step07_chew_cut_r(0.75, self_df_i, neff_self, div_pred = TRUE)
  outside_self_95 <- !is.finite(self_d2_eff) || (self_d2_eff > chew_self_95)

  is_reass_in <- (!is.null(mv$is_reass_in_dv) && isTRUE(mv$is_reass_in_dv[i])) || (!is.na(det_t) && tolower(trimws(det_t)) == "reassigned_passive")
  bf_pf <- if (!is.null(mv$bf_pf_dv) && is.finite(mv$bf_pf_dv[i])) mv$bf_pf_dv[i] else sym_bf_i
  p_pf_g <- if (!is.null(mv$p_pf_given_dv) && is.finite(mv$p_pf_given_dv[i])) mv$p_pf_given_dv[i] else mv$cda_given_p_dv[i]
  core_cap <- !is.null(mv$core_cap_dv) && !is.na(mv$core_cap_dv[i]) && (as.integer(mv$core_cap_dv[i]) == 1L)
  n_obs_blk <- if (!is.null(mv$n_obs_blk_dv) && is.finite(mv$n_obs_blk_dv[i])) as.integer(mv$n_obs_blk_dv[i]) else NA_integer_
  n_conc_blk <- if (!is.null(mv$n_conc_blk_dv) && is.finite(mv$n_conc_blk_dv[i])) as.integer(mv$n_conc_blk_dv[i]) else NA_integer_
  has_blk_data <- !is.na(n_obs_blk) && n_obs_blk >= 1L
  is_single_blk <- has_blk_data && (n_obs_blk <= 1L)

  pf_target <- if (!is.na(sym_tx_i) && nzchar(sym_tx_i) && sym_tx_i != given_sp) sym_tx_i
    else if (!is.null(morph_sp) && !is.na(morph_sp) && nzchar(morph_sp) && morph_sp != given_sp && .is_valid_packera_taxon_step07(morph_sp, bg_ctx$active_taxa)) morph_sp
    else NA_character_
  tgt_geo_ok <- !is.na(pf_target) && isTRUE(.eval_taxon_geo_plausibility_ctx(i, pf_target, bg_ctx, is_intra)$plausible)
  neff_tgt <- if (!is.na(pf_target) && !is.null(misid_ctx$neff_by_tx) && (pf_target %in% names(misid_ctx$neff_by_tx))) as.numeric(misid_ctx$neff_by_tx[[pf_target]]) else neff_self
  tgt_d2_use <- if (is.finite(sym_d2_i)) sym_d2_i else if (!is.na(pf_target) && !is.na(min_cong_tx_i) && min_cong_tx_i == pf_target && is.finite(min_cong_d2_i)) min_cong_d2_i else NA_real_
  tgt_df_use <- if (is.finite(sym_d2_i)) self_df_i else osr_df_i
  k_can_i <- if (!is.null(mv$num_can_axes_dv) && is.finite(mv$num_can_axes_dv[i]) && mv$num_can_axes_dv[i] >= 1L) as.integer(mv$num_can_axes_dv[i]) else 3L
  self_cd2_i <- if (!is.null(mv$self_can_d2_dv) && is.finite(mv$self_can_d2_dv[i])) mv$self_can_d2_dv[i] else NA_real_
  tgt_cd2_i <- if (!is.null(mv$cong_can_d2_dv) && is.finite(mv$cong_can_d2_dv[i])) mv$cong_can_d2_dv[i] else NA_real_
  closer_full_i <- !is.finite(tgt_d2_use) || !is.finite(self_d2_eff) || (tgt_d2_use < self_d2_eff)
  can_in_75 <- is.finite(tgt_cd2_i) && (tgt_cd2_i <= .step07_chew_cut_r(0.75, k_can_i, neff_tgt, div_pred = FALSE)) && closer_full_i
  can_in_80 <- is.finite(tgt_cd2_i) && (tgt_cd2_i <= .step07_chew_cut_r(0.80, k_can_i, neff_tgt, div_pred = FALSE)) && closer_full_i
  can_out_75 <- is.finite(self_cd2_i) && (self_cd2_i > .step07_chew_cut_r(0.75, k_can_i, neff_self, div_pred = FALSE))
  tgt_in_70 <- is.finite(tgt_d2_use) && (tgt_d2_use <= .step07_chew_cut_r(0.70, tgt_df_use, neff_tgt, div_pred = is.finite(sym_d2_i)))
  tgt_in_75 <- can_in_75 || (is.finite(tgt_d2_use) && (tgt_d2_use <= .step07_chew_cut_r(0.75, tgt_df_use, neff_tgt, div_pred = is.finite(sym_d2_i))))
  tgt_in_80 <- core_cap || can_in_80 || (is.finite(tgt_d2_use) && (tgt_d2_use <= .step07_chew_cut_r(0.80, tgt_df_use, neff_tgt, div_pred = is.finite(sym_d2_i))))
  tgt_in_85 <- tgt_in_80 || (is.finite(tgt_d2_use) && (tgt_d2_use <= .step07_chew_cut_r(0.85, tgt_df_use, neff_tgt, div_pred = is.finite(sym_d2_i))))

  # Open-set novelty lock: specimen outside self envelope AND all known congener 85% Chew-Hotelling envelopes (or conformal "NONE" outside self)
  cps_i <- if (!is.null(mv$conformal_set_dv) && !is.na(mv$conformal_set_dv[i])) toupper(trimws(as.character(mv$conformal_set_dv[i]))) else ""
  chew_self_85 <- .step07_chew_cut_r(0.85, self_df_i, neff_self, div_pred = TRUE)
  outside_self_85 <- !is.finite(self_d2_eff) || (self_d2_eff > chew_self_85)
  neff_osr <- max(as.numeric(osr_df_i) + 4.0, neff_tgt)
  in_any_cong_85 <- tgt_in_85 || (is.finite(min_cong_d2_i) && (min_cong_d2_i <= .step07_chew_cut_r(0.85, osr_df_i, neff_osr, div_pred = FALSE)))
  out_all_cong_85 <- is.finite(min_cong_d2_i) && !in_any_cong_85 && (if (is_intra || is_reass_in) outside_self_95 else outside_self_85)
  open_set_novelty_locked <- (identical(cps_i, "NONE") && outside_self_95) || out_all_cong_85

  # Multi-collector local deme ecotype shield (retaining G non-foliar organs or local G1/G2 DNA on divergent cluster)
  deme_shield_active <- isTRUE(misid_ctx$deme_shield[i]) || (isTRUE(misid_ctx$n_deme_75km[i] >= 4L) && isTRUE(misid_ctx$n_coll_75km[i] >= 2L) && isTRUE(sec_organ_supports_given) && (!has_blk_data || is.na(n_conc_blk) || n_conc_blk < 2L))

  # Pairwise ecological likelihood ratio LR_eco(T*, G) replacing 17-way raw rf_prob >= 0.55 & generalist soil lock
  rf_g_p <- mv$rf_given_p_dv[i]
  lr_eco <- NA_real_
  if (has_obs_edaph_i && !is.na(pf_target) && !is.na(rf_sp) && is.finite(rf_prob)) {
    if (rf_sp == pf_target && is.finite(rf_g_p)) lr_eco <- rf_prob / max(rf_g_p, 0.01)
    else if (rf_sp == given_sp && rf_prob >= 0.80) lr_eco <- (1.0 - rf_prob) / max(rf_prob, 0.01)
  }
  if (!is.finite(lr_eco) && has_obs_edaph_i && !is.na(pf_target) && !is.na(rf_sp) && rf_sp == pf_target && is.finite(edaph_z) && edaph_z > 2.0) lr_eco <- 2.5
  eco_veto_misid <- is.finite(lr_eco) && (lr_eco <= 0.25)
  eco_confirms_given <- has_obs_edaph_i && !is.na(rf_sp) && (rf_sp == given_sp) && is.finite(rf_prob) && (rf_prob >= 0.40) && (!is.finite(edaph_z) || edaph_z <= 1.5)

  # Asymmetric out-of-range biogeographic adjustment (> 350 km from G's Gold/Type anchors + USDA out_of_range + sympatric congener 80% core)
  d_gold_i <- misid_ctx$dist_to_given_gold_km[i]
  oor_relax <- (det_t %in% c("Tier_3_Bronze", "Tier_2_Silver")) && is_extralimital_st && is.finite(d_gold_i) && (d_gold_i > 350.0) && tgt_in_80 && tgt_geo_ok

  # Independent HGB & CDA prior-free agreement
  pf_hgb_tx <- if (!is.null(mv$pf_hgb_tx_dv) && !is.na(mv$pf_hgb_tx_dv[i]) && nzchar(mv$pf_hgb_tx_dv[i])) mv$pf_hgb_tx_dv[i] else if (!is.null(mv$hgb_tx_dv) && !is.na(mv$hgb_tx_dv[i]) && nzchar(mv$hgb_tx_dv[i])) mv$hgb_tx_dv[i] else NA_character_
  pf_hgb_p <- if (!is.null(mv$pf_hgb_p_dv) && is.finite(mv$pf_hgb_p_dv[i])) mv$pf_hgb_p_dv[i] else if (!is.null(mv$hgb_p_dv) && is.finite(mv$hgb_p_dv[i])) mv$hgb_p_dv[i] else NA_real_
  pf_lda_tx <- if (!is.null(mv$pf_lda_tx_dv) && !is.na(mv$pf_lda_tx_dv[i]) && nzchar(mv$pf_lda_tx_dv[i])) mv$pf_lda_tx_dv[i] else if (!is.null(mv$lin_cda_tx_dv) && !is.na(mv$lin_cda_tx_dv[i]) && nzchar(mv$lin_cda_tx_dv[i])) mv$lin_cda_tx_dv[i] else NA_character_
  pf_lda_p <- if (!is.null(mv$pf_lda_p_dv) && is.finite(mv$pf_lda_p_dv[i])) mv$pf_lda_p_dv[i] else if (!is.null(mv$lin_cda_p_dv) && is.finite(mv$lin_cda_p_dv[i])) mv$lin_cda_p_dv[i] else NA_real_
  has_dual_clf <- !is.na(pf_hgb_tx) && !is.na(pf_lda_tx)
  both_clf_agree <- if (has_dual_clf && !is.na(pf_target)) (pf_hgb_tx == pf_target && pf_lda_tx == pf_target) else TRUE
  both_clf_90 <- if (has_dual_clf && !is.na(pf_target)) {
    (pf_hgb_tx == pf_target && is.finite(pf_hgb_p) && pf_hgb_p >= 0.90) &&
    (pf_lda_tx == pf_target && is.finite(pf_lda_p) && pf_lda_p >= 0.90)
  } else {
    !is.na(pf_target) && !is.null(morph_sp) && (morph_sp == pf_target) && is.finite(eff_cda_prob) && (eff_cda_prob >= 0.90) && !vestiture_supports_given && any_non_outline_supports_alt
  }
  p_pf_tgt_est <- if (is.finite(bf_pf) && is.finite(p_pf_g)) min(1.0, bf_pf * p_pf_g) else if (is.finite(sym_pp_i)) sym_pp_i else cda_prob
  p_pf_pair <- if (is.finite(bf_pf)) (bf_pf / (1.0 + bf_pf)) else sym_pp_i
  marg_ok <- !is.finite(cda_marg) || (cda_marg >= 0.25) || (is.finite(bf_pf) && bf_pf >= 15.0)
  out_g75 <- core_cap || (can_out_75 && can_in_80) || !is.finite(self_d2_eff) || (self_d2_eff > chew_self_75)

  pf_reassign_pass <- FALSE; pf_reassign_reason <- ""; gold_audit_conflict <- FALSE; author_audit_conflict <- FALSE
  both_clf_self <- has_dual_clf && (pf_hgb_tx == given_sp) && (pf_lda_tx == given_sp)
  is_g1_geno_contra <- isTRUE(mv$has_geno_dv[i]) && !is.na(mv$geno_pred_dv[i]) && nzchar(trimws(as.character(mv$geno_pred_dv[i]))) && (mv$geno_pred_dv[i] != given_sp) &&
    !is.na(mv$geno_tier_dv[i]) && (mv$geno_tier_dv[i] %in% c("G1_Direct_Voucher", "G1_Exsiccatae_Isoduplicate")) &&
    (is.null(mv$geno_prob_dv) || !is.finite(mv$geno_prob_dv[i]) || mv$geno_prob_dv[i] >= 0.90)
  can_pf <- ok_bas_m_i && !is_intra && !is_type_specimen_i && !open_set_novelty_locked && !deme_shield_active &&
    !exs_supports_given && !geno_supports_given && !both_clf_self && !is.na(pf_target) && (pf_target != given_sp) && tgt_geo_ok && is.finite(bf_pf)
  blk_audit_ok <- !has_blk_data || is_single_blk || (!is.na(n_conc_blk) && n_conc_blk >= 2L)
  if (can_pf) {
    if (det_t == "Tier_1_Gold") {
      gold_bf_thr <- 100.0
      has_multi_bas_gold <- is.null(mv$bas_dv) || is.na(mv$bas_dv[i]) || (mv$bas_dv[i] >= 2L)
      if (is_g1_geno_contra) {
        pf_reassign_pass <- TRUE
        pf_reassign_reason <- sprintf("Stage 1 Reassign (Gold Direct G1 Nuclear Contradiction): %s refuted by direct G1 nuclear genomics (%s, BF_pf=%.1f); reassign to %s", given_sp, mv$geno_pred_dv[i], bf_pf, mv$geno_pred_dv[i])
      } else if (!is_single_blk && blk_audit_ok && has_multi_bas_gold && !eco_veto_misid && !eco_confirms_given && ((has_dual_clf && both_clf_agree) || (is.finite(eff_cda_prob) && eff_cda_prob >= 0.90)) && bf_pf >= gold_bf_thr && (tgt_in_75 || core_cap) && (outside_self_95 || core_cap || (can_out_75 && can_in_80))) {
        pf_reassign_pass <- TRUE
        pf_reassign_reason <- sprintf("Stage 1 Reassign (Gold Decisive Multi-Block Bayes Factor): %s refuted against sympatric %s (BF_pf=%.1f >= %.0f, HGB==LDA, blocks=%s); reassign to %s", given_sp, pf_target, bf_pf, gold_bf_thr, ifelse(has_blk_data, sprintf("%d/%d", n_conc_blk, n_obs_blk), "NA"), pf_target)
      } else if (bf_pf >= 25.0 && both_clf_agree && blk_audit_ok && (tgt_in_75 || core_cap) && (!is_single_blk || tgt_in_70)) {
        gold_audit_conflict <- TRUE
        pf_reassign_reason <- sprintf("Audit_Only_Gold_Conflict (Gold Quarantine Band): %s flagged against %s (BF_pf=%.1f >= 25, HGB==LDA, blocks=%s); quarantined from purified training centroids for manual review", given_sp, pf_target, bf_pf, ifelse(has_blk_data, sprintf("%d/%d", n_conc_blk, n_obs_blk), "NA"))
      }
    } else if (det_t == "Tier_1b_Author_Hypothesis") {
      if (is_g1_geno_contra) {
        pf_reassign_pass <- TRUE
        pf_reassign_reason <- sprintf("Stage 1 Reassign (Author Direct G1 Nuclear Contradiction): %s refuted by direct G1 nuclear genomics (%s, BF_pf=%.1f); reassign to %s", given_sp, mv$geno_pred_dv[i], bf_pf, mv$geno_pred_dv[i])
      } else if (bf_pf >= 25.0 && !eco_veto_misid && both_clf_agree && blk_audit_ok && tgt_in_80 && (!is_single_blk || tgt_in_70)) {
        author_audit_conflict <- TRUE
        pf_reassign_reason <- sprintf("Audit_Only_Author_Conflict (Author Authority Lock): %s flagged against %s (BF_pf=%.1f >= 25, HGB==LDA, blocks=%s) without direct G1 genomic contradiction; retained as %s for manual review", given_sp, pf_target, bf_pf, ifelse(has_blk_data, sprintf("%d/%d", n_conc_blk, n_obs_blk), "NA"), given_sp)
      }
    } else if (is_single_blk) {
      if (bf_pf >= 25.0 && tgt_in_70 && !eco_veto_misid) {
        pf_reassign_pass <- TRUE
        pf_reassign_reason <- sprintf("Stage 1 Reassign (Single-Block Incomplete-Sheet Prior-Free BF): %s refuted on single observed organ block (BF_pf=%.1f >= 25, inside %s 70%% Chew-Hotelling core); reassign to %s", given_sp, bf_pf, pf_target, pf_target)
      }
    } else {
      blk_ok <- !has_blk_data || (!is.na(n_conc_blk) && n_conc_blk >= 2L)
      if (blk_ok && !eco_veto_misid && tgt_in_80 && (out_g75 || oor_relax)) {
        if (det_t == "Tier_2_Silver") {
          bf_thr_s <- if (oor_relax || exs_supports_alt || (is.finite(lr_eco) && lr_eco >= 3.0)) 10.0 else 15.0
          if (bf_pf >= bf_thr_s && (both_clf_agree || exs_supports_alt || oor_relax) && (is.na(p_pf_tgt_est) || p_pf_tgt_est >= 0.72 || p_pf_pair >= 0.88 || oor_relax) && (marg_ok || oor_relax)) {
            pf_reassign_pass <- TRUE
            pf_reassign_reason <- sprintf("Stage 1 Reassign (Gold-Baseline Sympatric Bayes Factor%s): %s refuted by sympatric %s (BF_pf=%.1f >= %.0f, p_pf_given=%.3f, concordant_blocks=%s); reassign to %s",
              if (oor_relax) " + Out-of-Range 0.5x" else "", given_sp, pf_target, bf_pf, bf_thr_s, ifelse(is.finite(p_pf_g), p_pf_g, NA_real_), ifelse(has_blk_data, sprintf("%d/%d", n_conc_blk, n_obs_blk), "NA"), pf_target)
          }
        } else {
          bf_thr_b <- if (oor_relax) 5.0 else 10.0
          if (bf_pf >= bf_thr_b && (both_clf_agree || oor_relax) && (is.na(p_pf_tgt_est) || p_pf_tgt_est >= 0.72 || p_pf_pair >= 0.88 || oor_relax) && (marg_ok || oor_relax)) {
            pf_reassign_pass <- TRUE
            pf_reassign_reason <- sprintf("Stage 1 Reassign (Gold-Baseline Sympatric Bayes Factor%s): %s refuted by sympatric %s (BF_pf=%.1f >= %.0f, p_pf_given=%.3f, concordant_blocks=%s); reassign to %s",
              if (oor_relax) " + Out-of-Range 0.5x" else "", given_sp, pf_target, bf_pf, bf_thr_b, ifelse(is.finite(p_pf_g), p_pf_g, NA_real_), ifelse(has_blk_data, sprintf("%d/%d", n_conc_blk, n_obs_blk), "NA"), pf_target)
          }
        }
      }
    }
  }

  # Ambiguous Multi-Congener Exclusion: given taxon strongly refuted (P_pf(G) <= 0.05) AND genuinely outside G's 75% core (never inside G's 50% core or confirmed by ecology)
  p_amb_cut <- 0.05
  in_self_50 <- is.finite(self_d2_eff) && (self_d2_eff <= stats::qchisq(0.50, df = max(1L, as.integer(self_df_i))))
  ambiguous_exclude_pass <- ok_bas_m_i && !pf_reassign_pass && !gold_audit_conflict && !author_audit_conflict &&
    !(det_t %in% c("Tier_1_Gold", "Tier_1b_Author_Hypothesis")) && !is_intra && !is_type_specimen_i &&
    !open_set_novelty_locked && !deme_shield_active && !exs_supports_given && !geno_supports_given && !is_sensu_stricto_locked_i &&
    !in_self_50 && !eco_veto_misid && !eco_confirms_given &&
    is.finite(p_pf_g) && (p_pf_g <= p_amb_cut) && (in_any_cong_85 || can_in_80) && (outside_self_95 || out_g75)

  # Local target OSR verification on inbound Reassigned_Passive sheets
  inbound_rejected <- FALSE
  if (is_reass_in && !is_type_specimen_i) {
    if ((is.finite(self_d2_eff) && self_d2_eff > chew_self_95) || open_set_novelty_locked || pf_reassign_pass || ambiguous_exclude_pass) {
      inbound_rejected <- TRUE
    }
  }

  list(
    chew_self_95 = chew_self_95, outside_self_95 = outside_self_95,
    open_set_novelty_locked = open_set_novelty_locked, deme_shield_active = deme_shield_active,
    lr_eco = lr_eco, eco_veto_misid = eco_veto_misid, oor_relax = oor_relax,
    bf_pf = bf_pf, p_pf_g = p_pf_g, pf_target = pf_target, both_clf_agree = both_clf_agree,
    pf_reassign_pass = pf_reassign_pass, gold_audit_conflict = gold_audit_conflict,
    author_audit_conflict = author_audit_conflict, pf_reassign_reason = pf_reassign_reason,
    ambiguous_exclude_pass = ambiguous_exclude_pass, inbound_rejected = inbound_rejected,
    is_reass_in = is_reass_in, is_single_blk = is_single_blk, n_obs_blk = n_obs_blk, n_conc_blk = n_conc_blk
  )
}

apply_step07_mixed_mount_whole_sheet_guard <- function(
  df, mv, cl_ctx, status_calls, rec_taxa, triage_prios, triage_acts, rationales, treat_broad, treat_sub,
  hybrid_zone_cohesion_pass, hybrid_parent_1, hybrid_parent_2
) {
  mr_cons <- mv$multiramet_consistent_dv
  if (is.null(mr_cons) || length(mr_cons) != nrow(df)) {
    return(list(
      status_calls = status_calls, rec_taxa = rec_taxa, triage_prios = triage_prios, triage_acts = triage_acts,
      rationales = rationales, treat_broad = treat_broad, treat_sub = treat_sub,
      hybrid_zone_cohesion_pass = hybrid_zone_cohesion_pass, hybrid_parent_1 = hybrid_parent_1, hybrid_parent_2 = hybrid_parent_2,
      quarantined_sheets = character(0)
    ))
  }
  quar_sheets <- character(0)
  for (s_idx in mv$sheet_idx_list) {
    if (length(s_idx) < 2L || any(mv$is_type_dv[s_idx]) || any(status_calls[s_idx] %in% c("Confirmed_Type_Control", "Type_Synonymy_Candidate"))) next
    has_pf_split <- !is.null(mv$bf_pf_dv) && !is.null(mv$pf_hgb_tx_dv) &&
      any(treat_sub[s_idx] == "Misidentification_Reassign" & is.finite(mv$bf_pf_dv[s_idx]) & mv$bf_pf_dv[s_idx] >= 10.0) &&
      any((treat_sub[s_idx] %in% c("Confirmed_Species", "Ecophenotypic_Plasticity")) & is.finite(mv$bf_pf_dv[s_idx]) & mv$bf_pf_dv[s_idx] <= 0.50 & !is.na(mv$pf_hgb_tx_dv[s_idx]) & (mv$pf_hgb_tx_dv[s_idx] == cl_ctx$sp_clean_vec[s_idx]))
    if (!any(!is.na(mr_cons[s_idx]) & !as.logical(mr_cons[s_idx])) && !has_pf_split) next
    # Concordant multi-ramet reassignments to the exact same target species T* route normally
    all_conc_reassign <- all(treat_sub[s_idx] == "Misidentification_Reassign") && length(unique(stats::na.omit(rec_taxa[s_idx]))) == 1L
    if (all_conc_reassign) next
    eff_tx <- ifelse(treat_sub[s_idx] %in% c("Confirmed_Species", "Ecophenotypic_Plasticity", "Subspecies_Ecotype"), cl_ctx$sp_clean_vec[s_idx], rec_taxa[s_idx])
    bas_preds <- mv$orig_cda_pred_v[s_idx[cl_ctx$t1_pure_all[s_idx] & mv$orig_has_obs_morph_v[s_idx]]]
    bas_preds <- unique(stats::na.omit(bas_preds[nzchar(trimws(bas_preds))]))
    bas_preds <- bas_preds[!grepl("^(Morphotype_K[0-9]+|Ecotype_)", bas_preds)]
    has_tax_disagree <- (length(unique(stats::na.omit(eff_tx))) >= 2L) || (length(bas_preds) >= 2L) ||
      (any(treat_sub[s_idx] %in% c("Misidentification_Reassign", "Misidentification_Exclude_Ambiguous")) && any(treat_sub[s_idx] == "Confirmed_Species"))
    if (!has_tax_disagree) next
    tx_lbl <- paste(sort(unique(stats::na.omit(c(eff_tx, bas_preds)))), collapse = " + ")
    status_calls[s_idx] <- "Mixed_Herbarium_Mount_Quarantine"
    rec_taxa[s_idx] <- sprintf("Mixed Mount (%s)", if (nzchar(tx_lbl)) tx_lbl else "Discordant Ramets")
    triage_prios[s_idx] <- "HIGH"; triage_acts[s_idx] <- "Quarantine_Mixed_Herbarium_Mount"
    treat_broad[s_idx] <- "Misidentification / Cryptic Species"; treat_sub[s_idx] <- "Mixed_Herbarium_Mount_Quarantine"
    hybrid_zone_cohesion_pass[s_idx] <- FALSE; hybrid_parent_1[s_idx] <- NA_character_; hybrid_parent_2[s_idx] <- NA_character_
    rationales[s_idx] <- sprintf("Mixed-Mount Whole-Sheet Quarantine: Co-mounted ramets failed 2*Sigma_W Hotelling T^2 consistency with discordant taxonomic affinity (%s); entire catalogNumber quarantined from clean cohorts", if (nzchar(tx_lbl)) tx_lbl else "Discordant")
    quar_sheets <- c(quar_sheets, unique(mv$cat_sheet_vec[s_idx]))
  }
  list(
    status_calls = status_calls, rec_taxa = rec_taxa, triage_prios = triage_prios, triage_acts = triage_acts,
    rationales = rationales, treat_broad = treat_broad, treat_sub = treat_sub,
    hybrid_zone_cohesion_pass = hybrid_zone_cohesion_pass, hybrid_parent_1 = hybrid_parent_1, hybrid_parent_2 = hybrid_parent_2,
    quarantined_sheets = unique(quar_sheets)
  )
}

.eval_step07_sec_organ_pheno_row <- function(i, given_sp, cand_alt_sp, is_single_ramet_sheet, has_obs_doy_i, is_anth, clim_z_i, rf_given_p_i, bg_ctx, mv) {
  n_sec_giv <- 0L; n_sec_alt <- 0L; vest_giv <- FALSE
  if (!is.null(bg_ctx$sec_organ_mat) && length(bg_ctx$sec_organ_cols) > 0L && !is.na(cand_alt_sp) &&
      (given_sp %in% names(bg_ctx$sec_organ_med_by_tx)) && (cand_alt_sp %in% names(bg_ctx$sec_organ_med_by_tx))) {
    mg_v <- bg_ctx$sec_organ_med_by_tx[[given_sp]]; ma_v <- bg_ctx$sec_organ_med_by_tx[[cand_alt_sp]]
    for (sj in seq_along(bg_ctx$sec_organ_cols)) {
      vij <- bg_ctx$sec_organ_mat[i, sj]; mj <- bg_ctx$sec_organ_mad_pool[sj]
      if (is.finite(vij) && !is.null(mg_v) && !is.null(ma_v) && is.finite(mg_v[sj]) && is.finite(ma_v[sj]) && is.finite(mj) && abs(ma_v[sj] - mg_v[sj]) >= 1.5 * mj) {
        zg <- abs(vij - mg_v[sj]) / mj; za <- abs(vij - ma_v[sj]) / mj
        if (zg <= 1.25 && za >= 1.75) { n_sec_giv <- n_sec_giv + 1L; if (grepl("^blade_cie_l", bg_ctx$sec_organ_cols[sj])) vest_giv <- TRUE }
        else if (za <= 1.25 && zg >= 1.75) n_sec_alt <- n_sec_alt + 1L
      }
    }
  }
  ph_giv <- FALSE; ph_alt <- FALSE
  if (is_single_ramet_sheet && !is.na(cand_alt_sp) && has_obs_doy_i && is_anth && is.finite(mv$hop_doy_all[i]) &&
      (given_sp %in% names(bg_ctx$has_anthesis_doy_by_tx)) && (cand_alt_sp %in% names(bg_ctx$has_anthesis_doy_by_tx)) &&
      isTRUE(bg_ctx$has_anthesis_doy_by_tx[[given_sp]]) && isTRUE(bg_ctx$has_anthesis_doy_by_tx[[cand_alt_sp]]) &&
      (given_sp %in% names(mv$mu_theta_hop)) && (cand_alt_sp %in% names(mv$mu_theta_hop))) {
    th_g <- mv$mu_theta_hop[[given_sp]]; th_a <- mv$mu_theta_hop[[cand_alt_sp]]
    if (is.finite(.circ_arc_days_step07(th_g, th_a)) && .circ_arc_days_step07(th_g, th_a) >= 14.0) {
      th_o <- 2.0 * pi * (mv$hop_doy_all[i] / 365.25); dg <- .circ_arc_days_step07(th_o, th_g); da <- .circ_arc_days_step07(th_o, th_a)
      ph_giv <- (dg <= 10.0) && (da >= 16.0); ph_alt <- (da <= 10.0) && (dg >= 16.0)
    }
  }
  if (is.finite(clim_z_i) && clim_z_i > 3.5 && (!is.finite(rf_given_p_i) || rf_given_p_i < 0.25)) ph_giv <- FALSE
  list(sec_giv = (n_sec_giv >= 1L) && (n_sec_alt == 0L), sec_alt = (n_sec_alt >= 1L) && (n_sec_giv == 0L), vest_giv = vest_giv, ph_giv = ph_giv, ph_alt = ph_alt)
}
