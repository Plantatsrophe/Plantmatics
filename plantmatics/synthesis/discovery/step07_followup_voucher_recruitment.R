if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/synthesis/discovery/step07_followup_voucher_recruitment.R
# Conservative Post-Delimitation Follow-Up Voucher Recruitment Engine (Phase C3
# & Stage 6B). Enforces:
#   - Infraspecific varieties search ONLY Parent_Binomial + parent quarantines;
#     species-rank novelties cap cross-species Complex_Peer at Manual Review.
#   - Minority-bounded feature selection (<= 2 for low-N; <= min(8, floor(n1/3)))
#     and multi-class minimax rival-congener competition with prevalence prior.
#   - Zero hardcoded km caps: Zahn MST + Reverse-Jackknife (N >= 4) or exact
#     EPA L4 + SGMC bedrock polygon containment (N < 4) intersected with joint
#     climate + edaphic envelopes; no unsequenced disjunct High Confidence.
#   - Ungeoreferenced sheets restricted to verified anchor counties; specialist
#     & rival variety determinations protected unless G1 DNA overrides.
# Pure POSIX ERE compliant (zero Perl escapes); bit-exact 1-vs-N parallel parity.
# ==============================================================================

if (!exists("compute_scale_free_spatial_eco_gate_r", mode = "function") && file.exists("plantmatics/synthesis/discovery/step07_scale_free_spatial_gate.R")) {
  source("plantmatics/synthesis/discovery/step07_scale_free_spatial_gate.R")
}
if (!exists(".rec_fit_shrinkage_cda", mode = "function") && file.exists("plantmatics/synthesis/discovery/step07_followup_cda_utils.R")) {
  source("plantmatics/synthesis/discovery/step07_followup_cda_utils.R")
}
if (!exists("plantmatics_par_lapply", mode = "function") && file.exists("plantmatics/core/r_bridge/db_r_env_parallel.R")) {
  source("plantmatics/core/r_bridge/db_r_env_parallel.R")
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
    adaptive_radius_km = numeric(0), spatial_gate_mode = character(0), habitat_archetype = character(0),
    spatial_gate_status = character(0), local_cluster_gatherings = integer(0),
    edaphic_z = numeric(0), clim_z = numeric(0), enter_verified_eoo = logical(0), decimalLatitude = numeric(0), decimalLongitude = numeric(0),
    is_centroid_or_inst_coord = logical(0), is_sensitive_locality = logical(0),
    stateProvince = character(0), county = character(0), recordedBy = character(0), recordNumber = character(0),
    stringsAsFactors = FALSE
  )
}

run_followup_voucher_recruitment_r <- function(
  master_df, concepts_df, complex_peers_df = NULL, quarantine_df = NULL, rival_vhc_df = NULL, seed = 42L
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
  is_mm_quar <- (sub_m == "Mixed_Herbarium_Mount_Quarantine")
  is_quar <- df_all$._src_quar | (sub_m %in% c("Misidentification_Exclude_Ambiguous", "Unsequenced_Intergrade_Quarantine", "Inbound_Reassignment_Rejected", "Mixed_Herbarium_Mount_Quarantine"))
  pf_hgb_v <- .rec_chr(df_all, c("pf_hgb_predicted_taxon"), n); pf_lda_v <- .rec_chr(df_all, c("pf_lda_predicted_taxon"), n)
  cda_sp_v <- .rec_chr(df_all, c("cda_predicted_taxon"), n); bf_pf_v <- .rec_num(df_all, c("bf_prior_free_vs_given"), n)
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
  ck_v <- .rec_county_key(st_v, cty_v)
  rec_by_v <- .rec_chr(df_all, c("recordedBy"), n); rec_no_v <- .rec_chr(df_all, c("recordNumber"), n)
  dup_v <- .rec_dup_keys(df_all)

  peer_map <- list()
  if (is.data.frame(complex_peers_df) && nrow(complex_peers_df) > 0L &&
      all(c("species_standardized", "consensus_complex_id") %in% names(complex_peers_df))) {
    for (cid_l in unique(complex_peers_df$consensus_complex_id)) {
      sps <- unique(.rec_nz(complex_peers_df$species_standardized[complex_peers_df$consensus_complex_id == cid_l]))
      for (sp_x in sps) peer_map[[sp_x]] <- setdiff(sps, sp_x)
    }
  }
  all_anchor_cats <- unique(unlist(lapply(seq_len(nrow(concepts_df)), function(i) .rec_parse_set(concepts_df$anchor_catalog_numbers[i]))))
  has_rvhc <- is.data.frame(rival_vhc_df) && nrow(rival_vhc_df) > 0L && all(c("catalogNumber", "concept_id", "parent_species", "assignment_role") %in% names(rival_vhc_df))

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

    is_infrasp <- grepl("variety|infraspecific|subspecies", verd, ignore.case = TRUE) || grepl("[[:space:]]var\\.[[:space:]]|[[:space:]]subsp\\.[[:space:]]", f_name)
    idx_anc <- which(cat_v %in% anc_cats)
    anc_gath_keys <- unique(ifelse(nzchar(dup_v[idx_anc]), dup_v[idx_anc], cat_v[idx_anc]))
    is_low_n <- (length(idx_anc) < 5L) || (length(anc_gath_keys) < 3L)

    rival_var_groups <- list(); rival_var_cats <- character(0); rival_var_spec_cats <- character(0); rival_var_counties <- character(0); hom_type_cats <- character(0)
    if (has_rvhc) {
      sub_rv <- rival_vhc_df[.rec_nz(rival_vhc_df$parent_species) == par_sp, , drop = FALSE]
      if (nrow(sub_rv) > 0L) {
        r_role <- .rec_nz(sub_rv$assignment_role); r_cid <- .rec_nz(sub_rv$concept_id)
        r_cat <- .rec_nz(sub_rv$catalogNumber)
        r_tier <- if ("authority_tier" %in% names(sub_rv)) .rec_nz(sub_rv$authority_tier) else rep("", nrow(sub_rv))
        r_recog <- if ("is_recognized_rival" %in% names(sub_rv)) isTRUE_vec(sub_rv$is_recognized_rival) else rep(TRUE, nrow(sub_rv))
        hom_type_cats <- unique(c(hom_type_cats, r_cat[r_role == "Homotypic_Parent_Type"]))
        aut_cats <- unique(c(aut_cats, r_cat[r_role == "Autonym_Control"]))
        is_rvar <- (r_role == "Candidate_Concept") & (r_cid != cid) & nzchar(r_cid) & r_recog
        if (any(is_rvar)) {
          rival_var_cats <- unique(r_cat[is_rvar])
          rival_var_spec_cats <- unique(r_cat[is_rvar & (r_tier %in% c("Tier_0_Type", "Tier_1_Gold", "Tier_1b_Author_Hypothesis"))])
          for (rc_id in unique(r_cid[is_rvar])) {
            rc_idx <- which(cat_v %in% r_cat[is_rvar & r_cid == rc_id])
            if (length(rc_idx) >= 3L) rival_var_groups[[paste0("Var:", rc_id)]] <- rc_idx
            rival_var_counties <- unique(c(rival_var_counties, ck_v[rc_idx][nzchar(ck_v[rc_idx])]))
          }
        }
      }
    }
    for (j_c in setdiff(seq_len(nrow(concepts_df)), ci)) {
      if (.rec_nz(concepts_df$parent_species[j_c]) == par_sp) {
        jc_cats <- .rec_parse_set(concepts_df$anchor_catalog_numbers[j_c])
        jc_idx <- which(cat_v %in% jc_cats)
        rival_var_cats <- unique(c(rival_var_cats, jc_cats))
        rival_var_counties <- unique(c(rival_var_counties, ck_v[jc_idx][nzchar(ck_v[jc_idx])]))
        if (length(jc_idx) >= 3L) rival_var_groups[[paste0("Concept:", .rec_nz(concepts_df$concept_id[j_c]))]] <- jc_idx
      }
    }

    rival_excl <- unique(c(anc_cats, setdiff(all_anchor_cats, anc_cats), rival_var_cats))
    idx_par <- which(sp_v == par_sp & !is_quar & !is_taph & !(cat_v %in% rival_excl))
    if (length(idx_anc) < 1L || length(idx_par) < 4L) return(list(q = empty_q, n_screened = 0L, habitat_archetype = "Zonal_Matrix_Continuum"))

    peers <- setdiff(unique(c(peer_map[[par_sp]], .rec_parse_set(if ("complex_peer_species" %in% names(cr)) cr$complex_peer_species[1L] else ""))), c("", par_sp))
    # Infraspecific taxa strictly search Parent_Binomial + parent quarantines (zero Complex_Peer)
    idx_peer <- if (is_infrasp) integer(0) else which((sp_v %in% peers) & !is_quar & !is_taph & !(cat_v %in% anc_cats))
    quar_sp_allow <- if (is_infrasp) c(par_sp, "", "Unknown", "Unassigned_Packera") else c(par_sp, peers, "", "Unknown", "Unassigned_Packera")
    idx_quar <- which(is_quar & !is_taph & (sp_v %in% quar_sp_allow) & !(cat_v %in% anc_cats))
    idx_rvar_audit <- which(sp_v == par_sp & !is_quar & !is_taph & (cat_v %in% rival_var_cats) & !(cat_v %in% anc_cats))
    cand_pool <- unique(c(idx_par, idx_peer, idx_quar, idx_rvar_audit))
    cand_pool <- cand_pool[!((prot_type_v[cand_pool] | (cat_v[cand_pool] %in% hom_type_cats)) & !(cat_v[cand_pool] %in% own_typ_cats))]
    if (length(cand_pool) == 0L) return(list(q = empty_q, n_screened = 0L, habitat_archetype = "Zonal_Matrix_Continuum"))

    feat_cols <- .rec_select_features(df_all, idx_par, idx_anc, is_low_n = is_low_n)
    has_morph <- length(feat_cols) >= 2L
    is_g1 <- g_tier_v[cand_pool] %in% c("G1_Direct_Voucher", "G1_Exsiccatae_Isoduplicate")
    g1_confirms <- is_g1 & is.finite(g_prob_v[cand_pool]) & (g_prob_v[cand_pool] >= 0.90) &
      (tolower(g_pred_v[cand_pool]) %in% tolower(c(t_lbl, f_name, cid, "Open_Set_Novel_Lineage")))
    g1_conflict <- is_g1 & is.finite(g_prob_v[cand_pool]) & (g_prob_v[cand_pool] >= 0.90) & !g1_confirms & nzchar(g_pred_v[cand_pool])
    cyto_conflict <- is.finite(ent_cyto) & is.finite(pl_v[cand_pool]) & (pl_v[cand_pool] != ent_cyto)
    anc_dup_set <- unique(dup_v[idx_anc][nzchar(dup_v[idx_anc])])
    is_iso_dup <- nzchar(dup_v[cand_pool]) & (dup_v[cand_pool] %in% anc_dup_set)
    target_vhc_cats <- character(0)
    if (has_rvhc) {
      t_sub <- rival_vhc_df[.rec_nz(rival_vhc_df$concept_id) == cid & .rec_nz(rival_vhc_df$assignment_role) %in% c("", "Candidate_Concept"), , drop = FALSE]
      if (nrow(t_sub) > 0L) target_vhc_cats <- unique(.rec_nz(t_sub$catalogNumber))
    }
    has_target_vhc_slip <- cat_v[cand_pool] %in% target_vhc_cats

    nc_p <- length(cand_pool)
    prob_c <- rep(NA_real_, nc_p); bf_c <- rep(NA_real_, nc_p)
    d2_c <- rep(NA_real_, nc_p); d2_riv_c <- rep(NA_real_, nc_p)
    q_core <- NA_real_; q_rev <- NA_real_; single_anc_morph_ok <- FALSE
    q_core_vec <- rep(NA_real_, nc_p); q_rev_vec <- rep(NA_real_, nc_p)
    used_scalar_fb <- rep(FALSE, nc_p)
    ref_mask <- !is_quar & !is_taph & !(cat_v %in% anc_cats) & nzchar(sp_v)
    rival_sp_idx_list <- list()
    anc_st_u <- unique(.rec_norm_state(st_v[idx_anc])[nzchar(.rec_norm_state(st_v[idx_anc]))])
    cand_sp_rivals <- unique(c(
      peers,
      if (length(anc_st_u) > 0L) unique(sp_v[!is_quar & !is_taph & (.rec_norm_state(st_v) %in% anc_st_u)]) else character(0)
    ))
    cand_sp_rivals <- setdiff(cand_sp_rivals, c("", par_sp, "Packera sp. nov.", "Unknown", "Unassigned_Packera"))
    for (osp in cand_sp_rivals) {
      oi <- which(sp_v == osp & !is_quar & !is_taph & !(cat_v %in% anc_cats))
      if (length(oi) >= 4L) rival_sp_idx_list[[paste0("Sp:", osp)]] <- oi
    }

    if (has_morph) {
      X_all <- .rec_build_X(df_all, feat_cols)
      idx_tr <- c(idx_par, idx_anc); y_tr <- c(rep(0L, length(idx_par)), rep(1L, length(idx_anc)))
      X_tr <- X_all[idx_tr, , drop = FALSE]
      X_ref_pool <- X_all[ref_mask, , drop = FALSE]
      sp_ref_pool <- sp_v[ref_mask]

      # Multi-class rival centroids: infraspecific varieties compete against parent s.s. + recognized rival varieties;
      # species-rank novelties also compete against complex-peer and sympatric congeners in anchor states.
      rival_X_list <- list()
      for (rn in names(rival_var_groups)) rival_X_list[[rn]] <- X_all[rival_var_groups[[rn]], , drop = FALSE]
      if (!is_infrasp) for (rn in names(rival_sp_idx_list)) rival_X_list[[rn]] <- X_all[rival_sp_idx_list[[rn]], , drop = FALSE]

      blks <- .rec_deme_blocks(df_all, idx_tr)
      u_b0 <- unique(blks[y_tr == 0L]); u_b1 <- unique(blks[y_tr == 1L])
      k_f <- max(2L, min(5L, length(u_b0), length(u_b1)))
      f_b0 <- stats::setNames(((seq_along(u_b0) - 1L) %% k_f) + 1L, u_b0)
      f_b1 <- stats::setNames(((seq_along(u_b1) - 1L) %% k_f) + 1L, u_b1)
      fold_id <- ifelse(y_tr == 0L, f_b0[blks], f_b1[blks])

      oof_prob <- rep(NA_real_, length(idx_tr)); oof_bf <- rep(NA_real_, length(idx_tr))
      oof_d2 <- rep(NA_real_, length(idx_tr)); oof_d2_riv <- rep(NA_real_, length(idx_tr))
      if (length(u_b1) >= 2L) {
        for (fk in seq_len(k_f)) {
          te <- which(fold_id == fk); tr <- which(fold_id != fk)
          if (length(te) == 0L || sum(y_tr[tr] == 1L) < 1L || sum(y_tr[tr] == 0L) < 2L) next
          pf <- .rec_pred_shrinkage_cda(.rec_fit_shrinkage_cda(X_tr[tr, , drop = FALSE], y_tr[tr], X_pool_ref = X_ref_pool, sp_pool_ref = sp_ref_pool, rival_X_list = rival_X_list), X_tr[te, , drop = FALSE])
          oof_prob[te] <- pf$prob; oof_bf[te] <- pf$bf; oof_d2[te] <- pf$d2_target; oof_d2_riv[te] <- pf$d2_best_rival
        }
      }
      full_m <- .rec_fit_shrinkage_cda(X_tr, y_tr, X_pool_ref = X_ref_pool, sp_pool_ref = sp_ref_pool, rival_X_list = rival_X_list)
      full_p <- .rec_pred_shrinkage_cda(full_m, X_all[cand_pool, , drop = FALSE])

      prob_c <- full_p$prob; bf_c <- full_p$bf; d2_c <- full_p$d2_target; d2_riv_c <- full_p$d2_best_rival
      in_tr_m <- match(cand_pool, idx_tr)
      has_oof <- !is.na(in_tr_m) & is.finite(oof_prob[in_tr_m])
      prob_c[has_oof] <- oof_prob[in_tr_m[has_oof]]; bf_c[has_oof] <- oof_bf[in_tr_m[has_oof]]
      d2_c[has_oof] <- oof_d2[in_tr_m[has_oof]]; d2_riv_c[has_oof] <- pmin(d2_riv_c[has_oof], oof_d2_riv[in_tr_m[has_oof]])
      # Never score median-imputed rows lacking >= 2 finite primary features; route them to scalar organ CDA fallback
      n_fin_prim <- rowSums(is.finite(X_all[cand_pool, , drop = FALSE]))
      bad_prim <- n_fin_prim < 2L
      if (any(bad_prim)) {
        prob_c[bad_prim] <- NA_real_; bf_c[bad_prim] <- NA_real_; d2_c[bad_prim] <- NA_real_; d2_riv_c[bad_prim] <- NA_real_
      }

      p_dim <- length(feat_cols)
      chi75 <- as.numeric(stats::qchisq(0.75, df = p_dim))
      chi80 <- as.numeric(stats::qchisq(0.80, df = p_dim))
      chi90 <- as.numeric(stats::qchisq(0.90, df = p_dim))
      chi975 <- as.numeric(stats::qchisq(0.975, df = p_dim))
      anc_d2_oof <- oof_d2[y_tr == 1L & is.finite(oof_d2)]
      q_core <- if (!is_low_n && length(anc_d2_oof) >= 5L) min(as.numeric(stats::quantile(anc_d2_oof, probs = 0.75, na.rm = TRUE, names = FALSE)), chi80) else chi75
      q_rev <- if (!is_low_n && length(anc_d2_oof) >= 5L) min(as.numeric(stats::quantile(anc_d2_oof, probs = 0.90, na.rm = TRUE, names = FALSE)), chi975) else chi90
      q_core_vec[] <- q_core; q_rev_vec[] <- q_rev
      diff_m <- full_m$m1 - full_m$m0
      d2_m1_m0 <- as.numeric(sum((diff_m %*% full_m$Sigma_inv) * diff_m))
      single_anc_morph_ok <- (length(unique(cat_v[idx_anc])) >= 2L) || (is.finite(d2_m1_m0) && d2_m1_m0 >= chi90)
    }

    # Secondary Tier-A SQLite scalar organ-trait shrinkage CDA fallback (>= 3 measured traits) when primary PCs are NA
    miss_prim_loc <- which(!is.finite(prob_c))
    if (length(miss_prim_loc) > 0L && exists(".rec_score_scalar_organ_fallback_cda", mode = "function")) {
      fb_s <- .rec_score_scalar_organ_fallback_cda(
        df_all, idx_par, idx_anc, cand_pool, miss_prim_loc,
        ref_mask, sp_v, rival_var_groups, if (is_infrasp) list() else rival_sp_idx_list, is_low_n = is_low_n
      )
      hit_fb <- which(fb_s$used)
      if (length(hit_fb) > 0L) {
        kk <- miss_prim_loc[hit_fb]
        prob_c[kk] <- fb_s$prob[hit_fb]; bf_c[kk] <- fb_s$bf[hit_fb]
        d2_c[kk] <- fb_s$d2_target[hit_fb]; d2_riv_c[kk] <- fb_s$d2_best_rival[hit_fb]
        q_core_vec[kk] <- fb_s$q_core_vec[hit_fb]; q_rev_vec[kk] <- fb_s$q_rev_vec[hit_fb]
        used_scalar_fb[kk] <- TRUE
        if (!has_morph) {
          has_morph <- TRUE; q_core <- fb_s$q_core; q_rev <- fb_s$q_rev
          single_anc_morph_ok <- (length(unique(cat_v[idx_anc])) >= 2L)
        }
      }
    }

    allo_cty_flags <- if (exists("classify_anchor_counties_allopatry_r", mode = "function")) {
      classify_anchor_counties_allopatry_r(df_all, idx_anc, idx_par, rival_idx = unique(unlist(rival_var_groups)))
    } else logical(0)
    allo_anchor_ctys <- names(allo_cty_flags)[isTRUE_vec(allo_cty_flags)]

    sp_gate <- compute_scale_free_spatial_eco_gate_r(
      df_all, idx_anc, cand_pool, geno_g1_confirms = g1_confirms,
      proto_regs = .rec_parse_set(if ("protologue_ecoregions" %in% names(cr)) cr$protologue_ecoregions[1L] else ""),
      morph_hit_mask = if (has_morph) (is.finite(prob_c) & (prob_c >= 0.80) & (d2_c < d2_riv_c)) else (g1_confirms | is_iso_dup)
    )
    arch_nm <- if (!is.null(sp_gate$habitat_archetype)) sp_gate$habitat_archetype else "Zonal_Matrix_Continuum"
    is_azonal_arch <- !(arch_nm %in% c("", "Zonal_Matrix_Continuum"))
    src_pool <- ifelse(cand_pool %in% idx_quar, "Quarantined_NonTaphonomic", ifelse(cand_pool %in% idx_peer, "Complex_Peer", "Parent_Binomial"))

    prob_by_all <- rep(NA_real_, n); prob_by_all[cand_pool] <- prob_c; prob_by_all[idx_anc] <- 1.0
    mr_stat <- vapply(seq_along(cand_pool), function(k) {
      ri <- cand_pool[k]; sibs <- which(cat_v == cat_v[ri] & pid_v != pid_v[ri])
      if (length(sibs) > 0L && any(is.finite(prob_by_all[sibs]) & prob_by_all[sibs] < 0.50)) "Mixed_Mount_Partial_Annotation" else "Single_or_Concordant_Mount"
    }, character(1L))

    hidden_cong_veto <- if (exists(".rec_hidden_congener_veto_r", mode = "function") && length(rival_sp_idx_list) > 0L) {
      .rec_hidden_congener_veto_r(df_all, idx_anc, idx_par, cand_pool, rival_sp_idx_list)
    } else rep(FALSE, nc_p)

    keep_rows <- list()
    for (k in seq_along(cand_pool)) {
      if (g1_conflict[k] || cyto_conflict[k]) next
      pk <- prob_c[k]; bfk <- bf_c[k]; d2k <- d2_c[k]; d2rk <- d2_riv_c[k]
      q_ck <- if (is.finite(q_core_vec[k])) q_core_vec[k] else q_core
      q_rk <- if (is.finite(q_rev_vec[k])) q_rev_vec[k] else q_rev
      dna_or_dup <- g1_confirms[k] || is_iso_dup[k] || has_target_vhc_slip[k]
      if (has_morph) { if (!dna_or_dup && (!is.finite(pk) || !is.finite(d2k) || !is.finite(d2rk) || d2k >= d2rk || pk < 0.80)) next } else if (!dna_or_dup) next
      ri <- cand_pool[k]; sib_ri <- which(cat_v == cat_v[ri])
      s04_sh_bad <- any(sub_m[sib_ri] == "Misidentification_Reassign") ||
        any(nzchar(pf_hgb_v[sib_ri]) & nzchar(pf_lda_v[sib_ri]) & (pf_hgb_v[sib_ri] == pf_lda_v[sib_ri]) & (pf_hgb_v[sib_ri] != par_sp) & is.finite(bf_pf_v[sib_ri]) & (bf_pf_v[sib_ri] >= 10.0)) ||
        (any(nzchar(pf_hgb_v[sib_ri])) && all(!nzchar(pf_hgb_v[sib_ri]) | (pf_hgb_v[sib_ri] != par_sp)) && any(nzchar(cda_sp_v[sib_ri]) & (cda_sp_v[sib_ri] != par_sp)) && any(is.finite(bf_pf_v[sib_ri]) & (bf_pf_v[sib_ri] >= 5.0)))
      if (!g1_confirms[k] && (src_pool[k] != "Complex_Peer") && (hidden_cong_veto[k] || s04_sh_bad)) next
      st_sp <- sp_gate$spatial_status[k]
      # Drop ungeoreferenced sheets outside anchor counties & ecologically discordant disjunctions
      if (st_sp == "Ungeoreferenced_Outside_Anchor_County" && !dna_or_dup) next
      if (st_sp == "Uncorroborated_Spatial_Disjunction" && !g1_confirms[k]) next

      is_spec <- tier_v[ri] %in% c("Tier_1_Gold", "Tier_1b_Author_Hypothesis")
      # Pre-discovery parent autonym labels do not block unpublished novelties; Stage 6B varieties retain post-pub autonym protection
      has_rival_lbl <- (is_pub && (cat_v[ri] %in% aut_cats)) || (cat_v[ri] %in% rival_var_cats) || (src_pool[k] == "Complex_Peer")
      gold_conflict <- is_spec && has_rival_lbl && !g1_confirms[k]
      rival_lbl_conflict <- (cat_v[ri] %in% rival_var_cats) && !g1_confirms[k]
      is_mixed <- (mr_stat[k] == "Mixed_Mount_Partial_Annotation") || is_mm_quar[ri]
      cty_has_rival <- nzchar(ck_v[ri]) && (ck_v[ri] %in% rival_var_counties)
      is_allo_cty <- nzchar(ck_v[ri]) && (ck_v[ri] %in% allo_anchor_ctys) && !cty_has_rival
      eco_str_ok <- isTRUE(sp_gate$eco_strict_ok[k])
      eco_rev_ok <- isTRUE(sp_gate$eco_envelope_ok[k]) || (st_sp == "Ungeoreferenced_Anchor_County")

      # DNA-free High-Confidence paths (MST envelope + occupied EPA L4 outcrop/riparian habitats; county-only capped for azonal specialists)
      base_hi_guard <- (src_pool[k] != "Complex_Peer") && !gold_conflict && !rival_lbl_conflict && !is_mixed
      morph_ok <- has_morph && is.finite(pk) && is.finite(d2k) && is.finite(d2rk) && (d2k < d2rk)
      morph_hi_std <- morph_ok && (pk >= 0.95) && (bfk >= 20.0) && (d2k <= q_ck) && (d2k <= 0.50 * d2rk)
      morph_hi_arch <- morph_ok && (pk >= 0.96) && (bfk >= 30.0) && (d2k <= q_ck) && (d2k <= 0.45 * d2rk)
      morph_hi_ext <- morph_ok && (pk >= 0.98) && (bfk >= 50.0) && (d2k <= q_ck) && (d2k <= 0.40 * d2rk)
      path_a_dna_dup <- dna_or_dup && (!has_morph || !is.finite(pk) || pk >= 0.85) && (st_sp == "Ungeoreferenced_Anchor_County" || eco_str_ok || has_target_vhc_slip[k])
      path_b_geo <- single_anc_morph_ok && (st_sp == "Within_Scale_Free_Envelope") && eco_str_ok && (if (is_low_n) morph_hi_ext else morph_hi_std)
      path_b_arch <- single_anc_morph_ok && (st_sp %in% c("Within_L4_Habitat_Archipelago", "Within_L4_Riparian_Corridor")) && eco_str_ok && (if (is_low_n) morph_hi_ext else morph_hi_arch)
      path_c_cty <- (st_sp == "Ungeoreferenced_Anchor_County") && !cty_has_rival && (
        (is_allo_cty && (morph_hi_arch || has_target_vhc_slip[k])) ||
        (!is_azonal_arch && single_anc_morph_ok && morph_hi_ext)
      )
      st_sp_eff <- if (isTRUE(path_c_cty && is_allo_cty && base_hi_guard)) "Allopatric_Anchor_County_Verified" else st_sp

      high_ok <- base_hi_guard && (path_a_dna_dup || path_b_geo || path_b_arch || path_c_cty)
      is_l3_step <- (st_sp == "Within_L3_Habitat_Stepping_Stone")
      cand_ok <- (dna_or_dup && eco_rev_ok) || (
        morph_ok && (d2k <= q_rk) && eco_rev_ok && (
          (is_l3_step && (pk >= 0.82) && (bfk >= 5.0)) ||
          (!is_l3_step && (pk >= 0.80) && (bfk >= 4.0) && (st_sp %in% c("Within_Scale_Free_Envelope", "Within_L4_Habitat_Archipelago", "Within_L4_Riparian_Corridor", "Corroborated_Disjunct_Deme", "Ungeoreferenced_Anchor_County")))
        )
      )
      if (!high_ok && !cand_ok) next

      reasons <- c(
        if (src_pool[k] == "Complex_Peer") "Cross_Species_Complex_Peer_Review",
        if (gold_conflict) "Audit_Only_Gold_Conflict",
        if (rival_lbl_conflict && !gold_conflict) "Rival_Variety_Label_Conflict",
        if (is_l3_step) "L3_Province_Habitat_Stepping_Stone_Review",
        if (st_sp == "Corroborated_Disjunct_Deme") "Disjunct_Range_Extension_Review",
        if (st_sp == "Ungeoreferenced_Anchor_County" && is_azonal_arch && !high_ok) "Azonal_Specialist_Ungeoreferenced_Review",
        if (st_sp == "Ungeoreferenced_Anchor_County" && cty_has_rival) "Rival_Variety_Sympatric_County",
        if (st_sp == "Ungeoreferenced_Anchor_County" && !cty_has_rival && !is_azonal_arch && !high_ok) "Ungeoreferenced_Anchor_County_Bench_Verify",
        if (is_mixed) if (is_mm_quar[ri]) "Mixed_Mount_Quarantine_Manual_Review" else "Mixed_Mount_Partial_Annotation",
        if (!eco_str_ok && st_sp != "Ungeoreferenced_Anchor_County") "Eco_Climate_Margin_Review",
        if (has_morph && !single_anc_morph_ok && !high_ok) "Single_Anchor_Morph_Nested_Review",
        if (is_low_n && !high_ok) "Small_N_Anchor_Strict_Margin"
      )
      hi_reason <- if (isTRUE(used_scalar_fb[k])) "All_Gates_Passed_Scalar_Organ_CDA" else if (isTRUE(is_iso_dup[k] || has_target_vhc_slip[k])) "Verified_Duplicate_or_Historical_Slip" else "All_Gates_Passed"
      keep_rows[[length(keep_rows) + 1L]] <- data.frame(
        concept_id = cid, source_stage = s_stage, target_taxon_label = t_lbl,
        formal_or_provisional_name = if (nzchar(f_name)) f_name else t_lbl,
        parent_species = par_sp, taxonomic_verdict = verd, is_published_name = is_pub,
        catalogNumber = cat_v[ri], plant_individual_id = pid_v[ri], institutionCode = inst_v[ri],
        original_taxon = sp_v[ri], determiner_tier = tier_v[ri], source_pool = src_pool[k],
        annotation_tier = if (high_ok) "High_Confidence_Annotation_Reassign" else "Candidate_Paratype_Manual_Review",
        review_reason = if (high_ok) hi_reason else if (length(reasons) > 0L) paste(unique(reasons), collapse = ";") else "Moderate_Posterior_or_Conformal_Margin",
        multiramet_sheet_status = mr_stat[k],
        oof_posterior_prob = if (is.finite(pk)) round(pk, 4) else NA_real_,
        bf_target_vs_given = if (is.finite(bfk)) round(bfk, 3) else NA_real_,
        conformal_mahal_d2 = if (is.finite(d2k)) round(d2k, 3) else NA_real_,
        conformal_threshold_90 = if (is.finite(q_ck)) round(q_ck, 3) else NA_real_,
        min_anchor_dist_km = sp_gate$min_d_km[k], adaptive_radius_km = sp_gate$adaptive_radius_km,
        spatial_gate_mode = sp_gate$gate_mode, habitat_archetype = arch_nm, spatial_gate_status = st_sp_eff,
        local_cluster_gatherings = sp_gate$local_cluster_gatherings[k], edaphic_z = sp_gate$edaphic_z[k],
        clim_z = sp_gate$clim_z[k], enter_verified_eoo = isTRUE(high_ok) && !cent_v[ri] && is.finite(lat_v[ri]) && is.finite(lon_v[ri]),
        decimalLatitude = lat_v[ri], decimalLongitude = lon_v[ri], is_centroid_or_inst_coord = cent_v[ri],
        is_sensitive_locality = sens_v[ri], stateProvince = st_v[ri], county = cty_v[ri],
        recordedBy = rec_by_v[ri], recordNumber = rec_no_v[ri], stringsAsFactors = FALSE
      )
    }
    q_ci <- if (length(keep_rows) > 0L) do.call(rbind, keep_rows) else empty_q
    # Post-pass: propagate High-Confidence annotation slips across numbered exsiccatae duplicates
    hi_cats_ci <- unique(c(cat_v[idx_anc], if (nrow(q_ci) > 0L) q_ci$catalogNumber[q_ci$annotation_tier == "High_Confidence_Annotation_Reassign"] else character(0)))
    exs_conf_all <- .rec_bool(df_all, "exsiccatae_taxonomic_conflict", n)
    hi_dups <- unique(dup_v[cat_v %in% hi_cats_ci & grepl("^exs:", dup_v) & !exs_conf_all])
    if (length(hi_dups) > 0L) {
      have_hi_ci <- if (nrow(q_ci) > 0L) q_ci$catalogNumber[q_ci$annotation_tier == "High_Confidence_Annotation_Reassign"] else character(0)
      prop_rows <- list()
      for (k in seq_along(cand_pool)) {
        ri <- cand_pool[k]
        if (g1_conflict[k] || cyto_conflict[k] || mr_stat[k] == "Mixed_Mount_Partial_Annotation" || is_mm_quar[ri] || exs_conf_all[ri]) next
        if (!(dup_v[ri] %in% hi_dups) || (cat_v[ri] %in% have_hi_ci) || (cat_v[ri] %in% rival_var_cats)) next
        q_ck_p <- if (is.finite(q_core_vec[k])) q_core_vec[k] else q_core
        dup_morph_conflict <- is.finite(prob_c[k]) && (prob_c[k] < 0.25) && is.finite(d2_c[k]) && is.finite(q_ck_p) && (d2_c[k] > 1.5 * q_ck_p)
        prop_rows[[length(prop_rows) + 1L]] <- data.frame(
          concept_id = cid, source_stage = s_stage, target_taxon_label = t_lbl,
          formal_or_provisional_name = if (nzchar(f_name)) f_name else t_lbl,
          parent_species = par_sp, taxonomic_verdict = verd, is_published_name = is_pub,
          catalogNumber = cat_v[ri], plant_individual_id = pid_v[ri], institutionCode = inst_v[ri],
          original_taxon = sp_v[ri], determiner_tier = tier_v[ri], source_pool = src_pool[k],
          annotation_tier = if (dup_morph_conflict) "Candidate_Paratype_Manual_Review" else "High_Confidence_Annotation_Reassign",
          review_reason = if (dup_morph_conflict) "Exsiccatae_Duplicate_Morphology_Conflict_Review" else "Exsiccatae_Duplicate_Propagated",
          multiramet_sheet_status = mr_stat[k],
          oof_posterior_prob = if (is.finite(prob_c[k])) round(prob_c[k], 4) else NA_real_,
          bf_target_vs_given = if (is.finite(bf_c[k])) round(bf_c[k], 3) else NA_real_,
          conformal_mahal_d2 = if (is.finite(d2_c[k])) round(d2_c[k], 3) else NA_real_,
          conformal_threshold_90 = if (is.finite(q_ck_p)) round(q_ck_p, 3) else NA_real_,
          min_anchor_dist_km = sp_gate$min_d_km[k], adaptive_radius_km = sp_gate$adaptive_radius_km,
          spatial_gate_mode = sp_gate$gate_mode, habitat_archetype = arch_nm, spatial_gate_status = "Exsiccatae_Duplicate_Propagated",
          local_cluster_gatherings = sp_gate$local_cluster_gatherings[k], edaphic_z = sp_gate$edaphic_z[k],
          clim_z = sp_gate$clim_z[k], enter_verified_eoo = !dup_morph_conflict && !cent_v[ri] && is.finite(lat_v[ri]) && is.finite(lon_v[ri]),
          decimalLatitude = lat_v[ri], decimalLongitude = lon_v[ri], is_centroid_or_inst_coord = cent_v[ri],
          is_sensitive_locality = sens_v[ri], stateProvince = st_v[ri], county = cty_v[ri],
          recordedBy = rec_by_v[ri], recordNumber = rec_no_v[ri], stringsAsFactors = FALSE
        )
      }
      if (length(prop_rows) > 0L) {
        prop_df <- do.call(rbind, prop_rows)
        if (nrow(q_ci) > 0L) q_ci <- q_ci[!(q_ci$catalogNumber %in% prop_df$catalogNumber), , drop = FALSE]
        q_ci <- rbind(q_ci, prop_df)
      }
    }
    list(q = q_ci, n_screened = length(cand_pool), habitat_archetype = arch_nm)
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
      habitat_archetype = if (!is.null(outs[[i]]$habitat_archetype)) outs[[i]]$habitat_archetype else "Zonal_Matrix_Continuum",
      n_screened = as.integer(outs[[i]]$n_screened),
      n_high_confidence = sum(sub_q$annotation_tier == "High_Confidence_Annotation_Reassign"),
      n_manual_review = sum(sub_q$annotation_tier == "Candidate_Paratype_Manual_Review"),
      n_disjunct_review = sum(grepl("Disjunct_Range_Extension_Review|L3_Province_Habitat_Stepping_Stone_Review", sub_q$review_reason)),
      n_county_only_recruits = sum(sub_q$annotation_tier == "High_Confidence_Annotation_Reassign" & sub_q$spatial_gate_status %in% c("Ungeoreferenced_Anchor_County", "Allopatric_Anchor_County_Verified")),
      stringsAsFactors = FALSE
    )
  })
  list(annotation_queue = q_all, concept_summary = do.call(rbind, sum_rows))
}
