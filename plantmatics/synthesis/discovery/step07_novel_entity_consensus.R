if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/synthesis/discovery/step07_novel_entity_consensus.R
# Independent 5-Stream Entity-Level Consensus Adjudicator for Putative Novel
# Queries (Packera sp. nov.):
#   - Explicit opt-in grouping only (curated population_id / shared exsiccatae /
#     replicate pair -> else individual SOLO_<catalogNumber>; zero geo-merging).
#   - Zero-drop missing-evidence resilience: dynamic denominator
#     (n_divergent / n_evaluable_streams); MISSING is never scored as NESTED.
#   - Five taxonomic rank calls: Recommended_Hybrid_or_Allopolyploid (including
#     Candidate_Allopolyploid_Species), Recommended_New_Species (or
#     Candidate_New_Species_Pending_DNA), Recommended_Infraspecific_Variety,
#     Conspecific_Synonym, and Provisional_Single_Stream_Pending_Evidence.
# Pure POSIX ERE compliant.
# ==============================================================================

if (!exists("resolve_novel_entity_ids_r", mode = "function") || !exists("evaluate_novel_entity_niche_contrasts", mode = "function")) {
  for (.nu_p in c("plantmatics/synthesis/discovery/step07_novel_entity_niche_utils.R", file.path(dirname(c(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), unlist(lapply(sys.frames(), function(fr) fr$ofile)))), "step07_novel_entity_niche_utils.R"))) {
    if (!is.na(.nu_p) && nzchar(.nu_p) && file.exists(.nu_p)) { source(.nu_p); break }
  }
}
if (!exists("adjudicate_evolutionary_mode_rank_r", mode = "function")) {
  for (.as_p in c("plantmatics/synthesis/discovery/step07_adaptive_novel_streams.R", file.path(dirname(c(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), unlist(lapply(sys.frames(), function(fr) fr$ofile)))), "step07_adaptive_novel_streams.R"))) {
    if (!is.na(.as_p) && nzchar(.as_p) && file.exists(.as_p)) { source(.as_p); break }
  }
}
if (!exists("grow_gabriel_codeme_siblings_r", mode = "function")) {
  for (.nb_p in c("plantmatics/synthesis/discovery/step07_novel_historical_bridge.R", file.path(dirname(c(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), unlist(lapply(sys.frames(), function(fr) fr$ofile)))), "step07_novel_historical_bridge.R"))) {
    if (!is.na(.nb_p) && nzchar(.nb_p) && file.exists(.nb_p)) { source(.nb_p); break }
  }
}

evaluate_novel_entity_consensus <- function(
  df,
  user_q_csv = "data/taxonomy/user_query_vouchers.csv",
  cytology_summary_df = NULL,
  genomic_samples_df = NULL,
  gdi_delim_df = NULL,
  stage6b_varieties_df = NULL,
  complex_peers_df = NULL,
  manifest = NULL,
  target_genus = NULL,
  bauplan_id = "auto",
  evolutionary_mode = "auto",
  scale_calibrated_mm = NULL,
  gpa_df = NULL,
  famd_df = NULL,
  soil_contrast_df = NULL,
  iucn_df = NULL,
  single_locus_df = NULL,
  popgen_fst_df = NULL,
  ssr_df = NULL,
  historical_concepts_df = NULL,
  vhc_df = NULL
) {
  if (is.null(df) || !is.data.frame(df) || nrow(df) == 0L) return(list(entity_summary = data.frame(), voucher_details = data.frame()))
  df <- as.data.frame(df, stringsAsFactors = FALSE); n <- nrow(df)
  if (is.character(manifest) && length(manifest) == 1L) manifest <- load_step07_evidence_manifest_r(manifest)
  if (!is.list(manifest)) manifest <- list()
  eff_genus <- resolve_adaptive_target_genus_r(df, manifest = manifest, target_genus = target_genus)
  eff_bauplan <- if (!is.null(bauplan_id) && nzchar(bauplan_id) && bauplan_id != "auto") bauplan_id else if (!is.null(manifest$bauplan_id) && nzchar(manifest$bauplan_id)) as.character(manifest$bauplan_id) else "herb_rosette_cauline"
  eff_evo_mode <- if (!is.null(evolutionary_mode) && nzchar(evolutionary_mode) && evolutionary_mode != "auto") evolutionary_mode else if (!is.null(manifest$evolutionary_mode) && nzchar(manifest$evolutionary_mode)) as.character(manifest$evolutionary_mode) else "bifurcating_sexual_msc"
  eid_vec <- resolve_novel_entity_ids_r(df, user_q_csv = user_q_csv)
  df$novel_entity_id <- eid_vec
  nov_idx <- which(nzchar(eid_vec))
  if (length(nov_idx) == 0L) return(list(entity_summary = data.frame(), voucher_details = df[0L, , drop = FALSE]))

  # Enforce hard non-type invariant on all candidate novel vouchers
  df$is_type_specimen[nov_idx] <- FALSE
  if ("type_status" %in% names(df)) df$type_status[nov_idx] <- NA_character_

  sym_ctx <- detect_sympatric_novel_context_r(df, nov_idx, eid_vec, max_km = 5.0, genomic_df = genomic_samples_df)
  df$sympatric_context_flag <- sym_ctx$sympatric_context_flag
  df$sympatric_novel_entities <- sym_ctx$sympatric_novel_entities
  df$sympatric_congeners <- sym_ctx$sympatric_congeners

  sp_all <- .ne_chr(df, "species_standardized", n)
  ref_idx <- setdiff(which(nzchar(sp_all) & !.as_sp_nov_mask_r(sp_all)), nov_idx)
  uq_df <- .load_user_query_csv_r(user_q_csv)
  hint_map <- if (is.data.frame(uq_df) && nrow(uq_df) > 0L && all(c("catalogNumber", "nearest_reference_taxon_hint") %in% names(uq_df))) {
    stats::setNames(trimws(as.character(uq_df$nearest_reference_taxon_hint)), toupper(trimws(as.character(uq_df$catalogNumber))))
  } else character(0)

  g_coanc_all <- .ne_chr(df, "coancestry_cluster", n); g_qc_all <- .ne_bool(df, "geno_quality_pass", n)
  ref_coanc <- unique(g_coanc_all[ref_idx][g_qc_all[ref_idx] & nzchar(g_coanc_all[ref_idx])])

  cyto_by_sp <- list()
  if (!is.null(cytology_summary_df) && is.data.frame(cytology_summary_df) && nrow(cytology_summary_df) > 0L && "species_standardized" %in% names(cytology_summary_df)) {
    for (ci in seq_len(nrow(cytology_summary_df))) {
      tx_c <- trimws(as.character(cytology_summary_df$species_standardized[ci]))
      pl_c <- .ne_parse_ploidy_set(c(cytology_summary_df$reported_cytotypes[ci], cytology_summary_df$modal_ploidy_level[ci]))
      if (nzchar(tx_c) && length(pl_c) > 0L) cyto_by_sp[[tx_c]] <- pl_c
    }
  }
  if ("taxon_reported_cytotypes" %in% names(df)) {
    for (tx_r in unique(sp_all[ref_idx])) {
      if (!(tx_r %in% names(cyto_by_sp))) {
        pl_r <- .ne_parse_ploidy_set(df$taxon_reported_cytotypes[ref_idx[sp_all[ref_idx] == tx_r]])
        if (length(pl_r) > 0L) cyto_by_sp[[tx_r]] <- pl_r
      }
    }
  }

  gdi_by_ent <- list()
  u_ref_all <- sort(unique(sp_all[ref_idx]))
  seq_ref_taxa <- sort(unique(sp_all[ref_idx][g_qc_all[ref_idx]]))
  if (!is.null(gdi_delim_df) && is.data.frame(gdi_delim_df) && nrow(gdi_delim_df) > 0L && "taxon" %in% names(gdi_delim_df)) {
    gen_rx_nov <- sprintf("^%s sp\\. nov\\._", eff_genus)
    gen_rx_ref <- sprintf("^%s ", eff_genus)
    for (gi in seq_len(nrow(gdi_delim_df))) {
      tx_g <- trimws(as.character(gdi_delim_df$taxon[gi]))
      if (grepl(gen_rx_nov, tx_g) || grepl("^[A-Za-z]+ sp\\. nov\\._", tx_g)) {
        ek <- sub("^[A-Za-z]+ sp\\. nov\\._", "", tx_g)
        gdi_by_ent[[ek]] <- gdi_delim_df[gi, , drop = FALSE]
      } else if (nzchar(tx_g) && (grepl(gen_rx_ref, tx_g) || grepl("^[A-Z][a-z]+ [a-z]+", tx_g))) {
        seq_ref_taxa <- unique(c(seq_ref_taxa, tx_g))
      }
    }
  }

  uniq_eids <- sort(unique(eid_vec[nov_idx]))
  ref_pre_m <- if (exists("precompute_block_balanced_morph_ref_r", mode = "function")) precompute_block_balanced_morph_ref_r(df, ref_idx) else NULL
  var_pre_m <- if (exists("precompute_stage6b_variety_ref_r", mode = "function")) {
    precompute_stage6b_variety_ref_r(df, ref_idx, stage6b_varieties_df = stage6b_varieties_df, complex_peers_df = complex_peers_df, ref_pre = ref_pre_m)
  } else NULL
  eval_eid <- function(eid) {
    er <- which(eid_vec == eid)
    cats_e <- sort(unique(.ne_chr(df, "catalogNumber", n)[er]))
    hints_e <- unique(unname(hint_map[toupper(cats_e)])); hints_e <- hints_e[!is.na(hints_e) & nzchar(hints_e)]
    hint_sp <- if (length(hints_e) > 0L) hints_e[1L] else ""

    er_m <- if (exists("filter_novel_entity_primary_morph_rows_r", mode = "function")) filter_novel_entity_primary_morph_rows_r(df, er) else er
    osr_p_v <- .ne_num(df, c("open_set_novelty_p", "osr_p_value"), n)[er_m]
    min_d2_v <- .ne_num(df, "min_congener_mahal_d2", n)[er_m]
    osr_df_v <- .ne_num(df, c("open_set_df", "osr_df"), n)[er_m]; osr_df_v[!is.finite(osr_df_v) | osr_df_v < 1.0] <- 5.0
    cps_v <- .ne_chr(df, "conformal_prediction_set", n)[er_m]
    morph_near <- .resolve_novel_morph_nearest_r(df, ref_idx, er_m, ref_pre = ref_pre_m)
    has_morph <- any(is.finite(osr_p_v)) || any(is.finite(min_d2_v)) || nzchar(morph_near)
    cps_agg <- if (any(nzchar(cps_v))) {
      u_cp <- unique(unlist(strsplit(cps_v[nzchar(cps_v) & cps_v != "NONE"], ";", fixed = TRUE)))
      if (length(u_cp) == 0L) "NONE" else paste(sort(u_cp), collapse = ";")
    } else NA_character_

    g_qc_e <- g_qc_all[er]
    g_pred_e <- .ne_mode_chr(.ne_chr(df, "geno_predicted_taxon", n)[er][g_qc_e])
    g_raw_pred <- .ne_chr(df, "geno_predicted_taxon", n)[er][g_qc_e]
    g_sis_e <- .ne_mode_chr(.ne_chr(df, "nearest_tree_sister_taxon", n)[er][g_qc_e])
    g_q12_e <- suppressWarnings(max(.ne_num(df, "interspecific_ancestry_q12", n)[er][g_qc_e], na.rm = TRUE)); if (!is.finite(g_q12_e)) g_q12_e <- NA_real_
    g_fb_e <- suppressWarnings(max(.ne_num(df, "f_branch_max", n)[er][g_qc_e], na.rm = TRUE)); if (!is.finite(g_fb_e)) g_fb_e <- NA_real_
    g_adm_e <- any(.ne_bool(df, "is_geno_admixed", n)[er][g_qc_e])
    g_hyb_e <- .ne_mode_chr(.ne_chr(df, c("hybrid_generation_class", "geno_hybrid_class"), n)[er][g_qc_e])
    g_p1_e <- .ne_mode_chr(.ne_chr(df, "geno_parent_1", n)[er][g_qc_e]); g_p2_e <- .ne_mode_chr(.ne_chr(df, "geno_parent_2", n)[er][g_qc_e])
    g_coanc_e <- .ne_mode_chr(g_coanc_all[er][g_qc_e])
    g_gdi_e <- stats::median(.ne_num(df, "coalescent_gdi", n)[er][g_qc_e], na.rm = TRUE); if (!is.finite(g_gdi_e)) g_gdi_e <- NA_real_
    g_sproxy_e <- NA_real_; g_dxy_rat_e <- NA_real_; g_dxy_e <- NA_real_
    if (eid %in% names(gdi_by_ent)) {
      gr <- gdi_by_ent[[eid]]
      # Always authoritatively override stale pre-split DB gdi when per-entity coalescent table is supplied
      g_gdi_e <- if ("coalescent_gdi" %in% names(gr)) suppressWarnings(as.numeric(gr$coalescent_gdi[1L])) else NA_real_
      if (!is.finite(g_gdi_e)) g_gdi_e <- NA_real_
      if ("sister_theta_gdi_proxy" %in% names(gr)) g_sproxy_e <- suppressWarnings(as.numeric(gr$sister_theta_gdi_proxy[1L]))
      if ("dxy_to_sister_theta_ratio" %in% names(gr)) g_dxy_rat_e <- suppressWarnings(as.numeric(gr$dxy_to_sister_theta_ratio[1L]))
      if ("d_xy" %in% names(gr)) g_dxy_e <- suppressWarnings(as.numeric(gr$d_xy[1L]))
      if ("nearest_sister_taxon" %in% names(gr)) {
        sis_ov <- .ne_mode_chr(gr$nearest_sister_taxon[1L])
        if (nzchar(sis_ov)) g_sis_e <- sis_ov
      }
    }
    has_geno <- any(g_qc_e) && (nzchar(g_sis_e) || nzchar(g_pred_e) || any(nzchar(g_raw_pred)) || nzchar(g_coanc_e) || is.finite(g_gdi_e) || is.finite(g_sproxy_e) || is.finite(g_dxy_e))
    coanc_excl <- has_geno && nzchar(g_coanc_e) && length(ref_coanc) >= 1L && !(g_coanc_e %in% ref_coanc)
    open_rej_g <- has_geno && (any(.ne_bool(df, "geno_open_set_rejected", n)[er]) || coanc_excl || identical(g_hyb_e, "Divergent_NonHybrid_Lineage") || any(tolower(g_raw_pred) == "open_set_novel_lineage"))

    rec_nums_e <- sort(unique(.ne_chr(df, "recordNumber", n)[er]))
    rec_nums_e <- rec_nums_e[nzchar(rec_nums_e) & tolower(rec_nums_e) != "s.n."]
    rec_nums_str <- paste(rec_nums_e, collapse = ";")
    sym_flag_e <- any(df$sympatric_context_flag[er])
    sym_nov_e <- paste(sort(unique(unlist(strsplit(df$sympatric_novel_entities[er][nzchar(df$sympatric_novel_entities[er])], ";", fixed = TRUE)))), collapse = ";")
    sym_cong_vec <- sort(unique(unlist(strsplit(df$sympatric_congeners[er][nzchar(df$sympatric_congeners[er])], ";", fixed = TRUE))))
    sym_cong_e <- paste(sym_cong_vec, collapse = ";")
    niche_pre <- evaluate_novel_entity_niche_contrasts(df, ref_idx, er, sister_taxon = "", morph_nearest_taxon = morph_near)
    vcf_incomplete <- has_geno && length(seq_ref_taxa) > 0L && (length(seq_ref_taxa) < length(u_ref_all))
    hyb_pre <- has_geno && ((is.finite(g_q12_e) && g_q12_e >= 0.35) || (g_adm_e && is.finite(g_q12_e) && g_q12_e >= 0.25))
    max_mp <- suppressWarnings(max(c(.ne_num(df, "hgb_posterior_prob", n)[er_m], .ne_num(df, "cda_posterior_prob", n)[er_m], .ne_num(df, "linear_cda_posterior_prob", n)[er_m]), na.rm = TRUE))
    cps_vec <- if (!is.na(cps_agg) && nzchar(cps_agg) && cps_agg != "NONE") unlist(strsplit(cps_agg, ";", fixed = TRUE)) else character(0)
    morph_conf <- nzchar(morph_near) && (!nzchar(hint_sp) || identical(morph_near, hint_sp) || (!is.finite(max_mp) || max_mp >= 0.60) || (length(cps_vec) > 0L && !(hint_sp %in% cps_vec)))
    geno_outgroup_only <- vcf_incomplete && !hyb_pre && (open_rej_g || (!morph_conf && nzchar(hint_sp) && (hint_sp %in% u_ref_all))) && !(nzchar(hint_sp) && (hint_sp %in% seq_ref_taxa)) && !(morph_conf && (morph_near %in% seq_ref_taxa))
    geno_sis_obj <- if (has_geno && !geno_outgroup_only) (if (nzchar(g_sis_e)) g_sis_e else g_pred_e) else ""
    obj_sis <- if (morph_conf) morph_near else if (nzchar(geno_sis_obj)) geno_sis_obj else if (nzchar(hint_sp) && (hint_sp %in% u_ref_all)) "" else if (nzchar(morph_near)) morph_near else if (length(sym_cong_vec) > 0L) sym_cong_vec[1L] else if (nzchar(niche_pre$nearest_eco_congener)) niche_pre$nearest_eco_congener else ""
    used_hint_fb <- !nzchar(obj_sis) && nzchar(hint_sp)
    sister_eff <- if (nzchar(obj_sis)) obj_sis else if (nzchar(hint_sp)) hint_sp else if (nzchar(g_sis_e)) g_sis_e else if (length(u_ref_all) == 1L) u_ref_all[1L] else ""
    cand_ref_tx <- sister_eff
    ref_absent_in_vcf <- has_geno && length(seq_ref_taxa) > 0L && nzchar(sister_eff) && !(sister_eff %in% seq_ref_taxa)
    cav_parts <- c(
      if (ref_absent_in_vcf) sprintf("%s absent from %d-species nextRAD VCF (closest sequenced outgroup: %s)", sister_eff, length(seq_ref_taxa), ifelse(nzchar(g_sis_e), g_sis_e, "NA")) else NULL,
      if (used_hint_fb) "Target congener from curated reference_hint (objective morph/sequenced sister unavailable)" else if (nzchar(hint_sp) && nzchar(sister_eff) && sister_eff != hint_sp) sprintf("Curated reference_hint (%s) superseded by objective match (%s)", hint_sp, sister_eff) else NULL
    )
    geno_caveat <- paste(cav_parts, collapse = "; ")

    # Pillar 4: Scale-free Gabriel-Graph co-deme consolidation and parent reference de-contamination
    pre_hc <- if (exists("match_novel_entity_to_historical_synonym_r", mode = "function") && is.data.frame(historical_concepts_df) && nrow(historical_concepts_df) > 0L && nzchar(sister_eff)) {
      match_novel_entity_to_historical_synonym_r(df, er, ref_idx, sister_eff, "Recommended_Infraspecific_Variety", hist_concepts_df = historical_concepts_df, vhc_df = vhc_df, complex_peers_df = complex_peers_df)
    } else list(matched = FALSE, concept_id = "")
    codeme_res <- if (exists("grow_gabriel_codeme_siblings_r", mode = "function") && nzchar(sister_eff)) {
      grow_gabriel_codeme_siblings_r(df, er, ref_idx, sister_eff, vhc_df = vhc_df, matched_cid = if (isTRUE(pre_hc$matched)) pre_hc$concept_id else "")
    } else list(aug_idx = er, sibling_idx = integer(0), ref_idx_clean = ref_idx, is_allopatric_pocket = FALSE, n_gabriel_edges = 0L)
    er_aug <- codeme_res$aug_idx
    sib_idx <- codeme_res$sibling_idx
    ref_idx_e <- codeme_res$ref_idx_clean
    sib_cats <- if (length(sib_idx) > 0L) sort(unique(.ne_chr(df, "catalogNumber", n)[sib_idx])) else character(0)
    er_m_aug <- if (length(sib_idx) > 0L && exists("filter_novel_entity_primary_morph_rows_r", mode = "function")) filter_novel_entity_primary_morph_rows_r(df, er_aug) else er_m
    if (length(er_m_aug) == 0L) er_m_aug <- er_m

    df_e <- df
    if (length(sib_idx) > 0L && isTRUE(pre_hc$matched) && is.data.frame(historical_concepts_df) && exists("impute_locus_classicus_hopkins_doy_r", mode = "function")) {
      hc_r_i <- which(.nhb_nz(historical_concepts_df$concept_id) == pre_hc$concept_id)[1L]
      if (!is.na(hc_r_i)) df_e$hopkins_adjusted_doy <- impute_locus_classicus_hopkins_doy_r(df_e, er_aug, historical_concepts_df[hc_r_i, , drop = FALSE])
    }

    scale_ok_e <- resolve_scale_calibrated_flag_r(df_e, er_aug, manifest = manifest, scale_calibrated_mm = scale_calibrated_mm)
    m_extra <- .eval_morph_dist_and_intermediacy(df_e, ref_idx_e, er_m_aug, sister_eff, df$sympatric_congeners[er], ref_pre = if (length(sib_idx) > 0L) NULL else ref_pre_m)
    if (!isTRUE(scale_ok_e)) m_extra$size_z_vs_sister <- NA_real_
    min_osr_p <- if (any(is.finite(osr_p_v))) min(osr_p_v[is.finite(osr_p_v)]) else NA_real_
    med_d2 <- if (any(is.finite(min_d2_v))) stats::median(min_d2_v[is.finite(min_d2_v)]) else NA_real_
    med_df <- stats::median(osr_df_v, na.rm = TRUE)
    sz_div <- isTRUE(scale_ok_e) && is.finite(m_extra$size_z_vs_sister) && abs(m_extra$size_z_vs_sister) >= 2.25
    s1_morph <- if (!has_morph) "MISSING" else if (identical(cps_agg, "NONE") || (is.finite(min_osr_p) && min_osr_p < 0.05) || (sz_div && is.finite(m_extra$morph_D_vs_sister) && m_extra$morph_D_vs_sister >= 1.40) || (is.finite(med_d2) && med_d2 > stats::qchisq(0.95, df = med_df) && (!is.finite(m_extra$morph_D_vs_sister) || m_extra$morph_D_vs_sister >= 1.5))) "DIVERGENT" else if ((is.finite(min_osr_p) && min_osr_p < 0.15) || (is.finite(m_extra$morph_D_vs_sister) && m_extra$morph_D_vs_sister >= 1.0) || (isTRUE(scale_ok_e) && is.finite(m_extra$size_z_vs_sister) && abs(m_extra$size_z_vs_sister) >= 1.65)) "PARTIAL" else "NESTED"
    morph_tier <- if (s1_morph != "MISSING") (if (identical(eff_bauplan, "herb_rosette_cauline")) "PRIMARY_BASAL_ROSETTE" else paste0("PRIMARY_", toupper(eff_bauplan))) else "MISSING"
    if (s1_morph == "MISSING" && exists("eval_secondary_organ_novel_morph_r", mode = "function")) {
      sec_m <- eval_secondary_organ_novel_morph_r(df_e, ref_idx_e, er_aug, sister_taxon = sister_eff)
      if (isTRUE(sec_m$has_secondary_morph)) {
        s1_morph <- sec_m$sec_status
        morph_tier <- "SECONDARY_ORGAN_ONLY"
        if (!nzchar(morph_near) && nzchar(sec_m$sec_nearest_taxon)) morph_near <- sec_m$sec_nearest_taxon
        if (!nzchar(sister_eff) && nzchar(sec_m$sec_nearest_taxon)) sister_eff <- sec_m$sec_nearest_taxon
        if (!is.finite(min_osr_p)) min_osr_p <- sec_m$sec_osr_p
        if (!is.finite(med_d2)) med_d2 <- sec_m$sec_min_d2
        if (!is.finite(m_extra$morph_D_vs_sister)) m_extra$morph_D_vs_sister <- sec_m$sec_morph_D_vs_sister
      }
    }
    pm_res <- eval_polymorphic_morph_stream_r(
      df_e, ref_idx_e, er_m_aug, sister_eff, s1_morph, morph_tier, m_extra,
      scale_calibrated_mm = scale_ok_e, gpa_df = gpa_df, famd_df = famd_df, cats_e = cats_e, eid = eid
    )
    s1_morph <- pm_res$s1_morph; morph_tier <- pm_res$morph_tier
    m_extra$size_z_vs_sister <- pm_res$size_z_vs_sister; m_extra$morph_D_vs_sister <- pm_res$morph_D_vs_sister

    niche_e <- evaluate_novel_entity_niche_contrasts(df_e, ref_idx_e, er_aug, sister_taxon = sister_eff, morph_nearest_taxon = morph_near)
    if (!nzchar(sister_eff) && nzchar(niche_e$nearest_eco_congener)) sister_eff <- niche_e$nearest_eco_congener
    var_match <- if (exists("eval_two_tier_stage6b_variety_match_r", mode = "function")) {
      eval_two_tier_stage6b_variety_match_r(df_e, ref_idx_e, er_m_aug, sister_eff, cps_agg = cps_agg, ref_pre = ref_pre_m, var_pre = var_pre_m)
    } else list(local_complex_conformal_set = NA_character_, matched_confirmed_variety = "", matched_variety_morph_D = NA_real_, matched_variety_edaphic_z = NA_real_)
    ez_s <- niche_e$edaphic_z_vs_sister; cz_s <- niche_e$clim_z_vs_sister
    s2_eco <- if (!is.finite(ez_s) && !is.finite(niche_e$min_congener_edaphic_z)) "MISSING" else if ((is.finite(ez_s) && ez_s > 2.5) || (isTRUE(niche_e$substrate_shift_flag) && is.finite(ez_s) && ez_s > 1.8)) "DIVERGENT" else if ((is.finite(ez_s) && ez_s > 1.5) || (is.finite(cz_s) && cz_s > 2.0) || isTRUE(niche_e$substrate_shift_flag)) "PARTIAL" else "NESTED"
    pe_res <- eval_polymorphic_eco_stream_r(eid, sister_eff, s2_eco, ez_s, soil_contrast_df = soil_contrast_df, iucn_df = iucn_df)
    s2_eco <- pe_res$s2_eco; ez_s <- pe_res$edaphic_z_vs_sister; eco_ev_tier <- pe_res$eco_evidence_tier
    s3_pheno <- if (!is.finite(niche_e$delta_doy_vs_sister)) "MISSING" else if (abs(niche_e$delta_doy_vs_sister) >= 21.0) "DIVERGENT" else if (abs(niche_e$delta_doy_vs_sister) >= 12.0) "PARTIAL" else "NESTED"

    is_contemp_hyb <- has_geno && (
      (is.finite(g_q12_e) && g_q12_e >= 0.35) ||
      (g_hyb_e %in% c("F1_Hybrid", "F2_Hybrid", "BC1_Parent_1", "BC1_Parent_2", "F2_Backcross", "Recent_Admixed", "Contemporary_Hybrid_Backcross")) ||
      (g_adm_e && is.finite(g_q12_e) && g_q12_e >= 0.25) ||
      (is.finite(g_fb_e) && g_fb_e >= 0.10 && isTRUE(m_extra$sympatric_morph_intermediate))
    )
    eff_gdi <- if (is.finite(g_gdi_e)) g_gdi_e else g_sproxy_e
    s4_geno <- if (!has_geno) "MISSING" else if (is_contemp_hyb) "HYBRID" else if (!ref_absent_in_vcf && open_rej_g && (!is.finite(g_q12_e) || g_q12_e < 0.25) && ((is.finite(eff_gdi) && eff_gdi > 0.70) || (coanc_excl && is.finite(g_dxy_rat_e) && g_dxy_rat_e >= 1.50))) "DIVERGENT" else if (open_rej_g || coanc_excl || (is.finite(eff_gdi) && eff_gdi >= 0.20)) "PARTIAL" else "NESTED"
    pg_res <- eval_polymorphic_geno_stream_r(
      df, er, eid, s4_geno, evo_mode = eff_evo_mode,
      single_locus_df = single_locus_df, popgen_fst_df = popgen_fst_df, ssr_df = ssr_df
    )
    s4_geno <- pg_res$s4_geno; mol_ev_tier <- pg_res$molecular_evidence_tier; sl_capped <- isTRUE(pg_res$single_locus_capped)
    if (nzchar(pg_res$molecular_caveat)) geno_caveat <- paste(c(if (nzchar(geno_caveat)) geno_caveat else NULL, pg_res$molecular_caveat), collapse = "; ")
    if (nzchar(pm_res$scale_firewall_note)) geno_caveat <- paste(c(if (nzchar(geno_caveat)) geno_caveat else NULL, pm_res$scale_firewall_note), collapse = "; ")

    # Cytology is evaluated strictly on empirical C1/C2 voucher counts (never Step 06 RADseq inferred_cytotype).
    ctier_er <- toupper(.ne_chr(df, "cytology_linkage_tier", n)[er])
    emp_ok_er <- !nzchar(ctier_er) | grepl("^C[12]_", ctier_er)
    ent_pl <- .ne_parse_ploidy_set(.ne_num(df, c("voucher_ploidy_level", "geno_ploidy_level"), n)[er][emp_ok_er])
    sis_pl <- if (nzchar(sister_eff) && sister_eff %in% names(cyto_by_sp)) cyto_by_sp[[sister_eff]] else integer(0)
    ent_pl_lbl <- if (length(ent_pl) > 0L) paste0(paste(ent_pl, collapse = "/"), "x") else NA_character_
    sis_pl_lbl <- if (length(sis_pl) > 0L) paste0(paste(sis_pl, collapse = "/"), "x") else NA_character_
    s5_cyto <- if (length(ent_pl) == 0L || length(sis_pl) == 0L) "MISSING" else if (all(ent_pl %in% sis_pl)) "NESTED" else if (any(ent_pl %in% c(4L, 6L, 8L)) && all(sis_pl == 2L)) "DIVERGENT" else if (any(ent_pl == 3L) || !all(ent_pl %in% sis_pl)) "PARTIAL" else "NESTED"

    stream_vec <- c(Morphology = s1_morph, Ecology = s2_eco, Phenology = s3_pheno, Phylogenomics = s4_geno, Cytology = s5_cyto)
    eval_mask <- stream_vec != "MISSING"
    n_eval <- sum(eval_mask); n_div <- sum(stream_vec == "DIVERGENT"); n_part <- sum(stream_vec == "PARTIAL"); n_nest <- sum(stream_vec == "NESTED")
    miss_list <- paste(names(stream_vec)[!eval_mask], collapse = ";")
    is_allo_4x <- is_contemp_hyb && any(ent_pl %in% c(4L, 6L)) && coanc_excl
    has_herit_div <- (s1_morph == "DIVERGENT") || (s4_geno == "DIVERGENT") || (s5_cyto == "DIVERGENT")
    is_sterile_3x <- (!is_contemp_hyb) && (length(ent_pl) > 0L && all(ent_pl == 3L)) && (s3_pheno == "MISSING") && !(s1_morph == "DIVERGENT" && s2_eco == "DIVERGENT")

    target_parent <- if (nzchar(sister_eff)) sister_eff else "Unresolved_Congener"
    sec_uncorrob <- identical(morph_tier, "SECONDARY_ORGAN_ONLY") && s4_geno == "MISSING" && (s1_morph %in% c("DIVERGENT", "PARTIAL")) && (sum(stream_vec[-1L] %in% c("DIVERGENT", "PARTIAL")) == 0L)
    matched_var <- if (!is.null(var_match$matched_confirmed_variety)) as.character(var_match$matched_confirmed_variety) else ""
    matches_s6b_var <- nzchar(matched_var) && !is_allo_4x && !is_contemp_hyb && !is_sterile_3x && s4_geno != "DIVERGENT" && s5_cyto != "DIVERGENT"
    multi_part_var <- (n_div == 0L) && (n_part >= 3L) && (s1_morph == "PARTIAL") &&
      ((s2_eco == "PARTIAL") || (s3_pheno == "PARTIAL")) && (s4_geno != "NESTED") && !is_contemp_hyb &&
      ((s4_geno == "PARTIAL" && isTRUE(open_rej_g)) || (!has_geno && s2_eco == "PARTIAL" && s3_pheno == "PARTIAL"))
    adj_res <- adjudicate_evolutionary_mode_rank_r(
      evo_mode = eff_evo_mode, target_genus = eff_genus, eid = eid, target_parent = target_parent,
      s1_morph = s1_morph, s2_eco = s2_eco, s3_pheno = s3_pheno, s4_geno = s4_geno, s5_cyto = s5_cyto,
      n_eval = n_eval, n_div = n_div, n_part = n_part, n_nest = n_nest,
      is_allo_4x = is_allo_4x, is_contemp_hyb = is_contemp_hyb, is_sterile_3x = is_sterile_3x,
      matches_s6b_var = matches_s6b_var, matched_var = matched_var, sec_uncorrob = sec_uncorrob,
      ref_absent_in_vcf = ref_absent_in_vcf, single_locus_capped = sl_capped,
      ent_pl = ent_pl, ent_pl_lbl = ent_pl_lbl, g_p1_e = g_p1_e, g_p2_e = g_p2_e, g_q12_e = g_q12_e, g_fb_e = g_fb_e,
      multi_part_var = multi_part_var
    )
    rec_rank <- adj_res$rec_rank; rec_label <- adj_res$rec_label; target_parent <- adj_res$target_parent

    # Pillar 3: ICN Art. 11.2 Auto-Adoption of Validly Published Historical Priority Basionyms
    hc_hit <- if (exists("match_novel_entity_to_historical_synonym_r", mode = "function") && is.data.frame(historical_concepts_df) && nrow(historical_concepts_df) > 0L) {
      match_novel_entity_to_historical_synonym_r(df_e, er_aug, ref_idx_e, target_parent, rec_rank, hist_concepts_df = historical_concepts_df, vhc_df = vhc_df, complex_peers_df = complex_peers_df)
    } else list(matched = FALSE, concept_id = "", basionym_name = "", recommended_packera_comb = "", nomenclatural_action_needed = "", match_tier = "", upgraded_rank = rec_rank)
    if (isTRUE(hc_hit$matched)) {
      rec_rank <- hc_hit$upgraded_rank
      yr_tag <- if (is.finite(hc_hit$publication_year)) sprintf(" (%d)", as.integer(hc_hit$publication_year)) else ""
      rec_label <- sprintf("Resurrect %s [%s; basionym: %s%s]", hc_hit$recommended_packera_comb, eid, hc_hit$basionym_name, yr_tag)
    }
    todo_str <- build_bauplan_followup_checklist_r(
      bauplan_id = eff_bauplan, s1_morph = s1_morph, morph_tier = morph_tier, s3_pheno = s3_pheno,
      s4_geno = s4_geno, s5_cyto = s5_cyto, single_locus_capped = sl_capped, scale_calibrated_mm = scale_ok_e,
      g_gdi_e = g_gdi_e, ref_absent_in_vcf = ref_absent_in_vcf, cand_ref_tx = cand_ref_tx,
      ent_pl = ent_pl, sym_flag_e = sym_flag_e, sym_cong_e = sym_cong_e, sym_nov_e = sym_nov_e
    )

    sum_row <- data.frame(
      novel_entity_id = eid, n_vouchers = length(cats_e), n_seed_vouchers = length(cats_e),
      n_codeme_augmented_vouchers = length(sib_cats), codeme_recruited_catalogs = paste(sib_cats, collapse = ";"),
      catalog_numbers = paste(cats_e, collapse = ";"),
      voucher_record_numbers = rec_nums_str,
      states_counties = paste(sort(unique(paste(.ne_chr(df, "stateProvince", n)[er], .ne_chr(df, "county", n)[er], sep = ": "))), collapse = "; "),
      decimalLatitude = round(stats::median(.ne_num(df, c("decimalLatitude", "latitude"), n)[er], na.rm = TRUE), 5),
      decimalLongitude = round(stats::median(.ne_num(df, c("decimalLongitude", "longitude"), n)[er], na.rm = TRUE), 5),
      reference_hint = hint_sp, target_parent_or_sister = target_parent, geno_sampling_caveat = geno_caveat,
      stream_morphology = s1_morph, stream_ecology = s2_eco, stream_phenology = s3_pheno,
      stream_phylogenomics = s4_geno, stream_cytology = s5_cyto,
      n_divergent_streams = as.integer(n_div), n_partial_streams = as.integer(n_part),
      n_evaluable_streams = as.integer(n_eval), consensus_fraction = sprintf("%d/%d", as.integer(n_div), as.integer(n_eval)),
      missing_streams_list = miss_list,
      recommended_rank = rec_rank, recommended_label = rec_label,
      matched_historical_concept_id = if (isTRUE(hc_hit$matched)) hc_hit$concept_id else "",
      matched_historical_basionym = if (isTRUE(hc_hit$matched)) hc_hit$basionym_name else "",
      recommended_packera_comb = if (isTRUE(hc_hit$matched)) hc_hit$recommended_packera_comb else "",
      nomenclatural_action_needed = if (isTRUE(hc_hit$matched)) hc_hit$nomenclatural_action_needed else "",
      historical_priority_match_tier = if (isTRUE(hc_hit$matched)) hc_hit$match_tier else "",
      morph_evidence_tier = morph_tier,
      morph_nearest_taxon = morph_near, conformal_prediction_set = cps_agg,
      local_complex_conformal_set = var_match$local_complex_conformal_set,
      matched_confirmed_variety = matched_var,
      matched_variety_morph_D = var_match$matched_variety_morph_D,
      matched_variety_edaphic_z = var_match$matched_variety_edaphic_z,
      min_congener_mahal_d2 = round(med_d2, 3), open_set_novelty_p = round(min_osr_p, 5), morph_D_vs_sister = m_extra$morph_D_vs_sister,
      size_z_vs_sister = m_extra$size_z_vs_sister, basal_blade_length_mm_med = m_extra$basal_blade_length_mm_med,
      edaphic_z_vs_sister = ez_s, min_congener_edaphic_z = niche_e$min_congener_edaphic_z,
      nearest_eco_congener = niche_e$nearest_eco_congener, clim_z_vs_sister = cz_s,
      substrate_shift_flag = isTRUE(niche_e$substrate_shift_flag), substrate_contrast_note = niche_e$substrate_contrast_note,
      delta_doy_vs_sister = niche_e$delta_doy_vs_sister,
      geno_sister_taxon = g_sis_e, geno_d_xy = g_dxy_e, coalescent_gdi = g_gdi_e, sister_theta_gdi_proxy = g_sproxy_e,
      dxy_to_sister_theta_ratio = g_dxy_rat_e, interspecific_ancestry_q12 = g_q12_e,
      f_branch_max = g_fb_e, coancestry_cluster = g_coanc_e, coancestry_exclusive = coanc_excl,
      entity_cytotype = ent_pl_lbl, sister_cytotype = sis_pl_lbl,
      sympatric_context_flag = sym_flag_e, sympatric_novel_entities = sym_nov_e, sympatric_congeners = sym_cong_e,
      sympatric_morph_intermediate = isTRUE(m_extra$sympatric_morph_intermediate),
      candidate_type_note = "Candidate potential type voucher (NOT a published nomenclatural type)",
      target_genus = eff_genus, bauplan_id = eff_bauplan, evolutionary_mode = eff_evo_mode,
      scale_calibrated_mm = isTRUE(scale_ok_e), eco_evidence_tier = eco_ev_tier,
      molecular_evidence_tier = mol_ev_tier, single_locus_capped = isTRUE(sl_capped),
      follow_up_checklist = todo_str,
      stringsAsFactors = FALSE
    )
    list(sum_row = sum_row, sib_idx = sib_idx, eid = eid)
  }
  nw_ne <- if (length(uniq_eids) >= 2L && exists("plantmatics_par_lapply", mode = "function") && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(64L, length(uniq_eids)) else 1L
  eval_outs <- if (nw_ne > 1L) plantmatics_par_lapply(uniq_eids, eval_eid, mc.cores = nw_ne) else lapply(uniq_eids, eval_eid)
  ent_df <- do.call(rbind, lapply(eval_outs, `[[`, "sum_row"))
  nov_v_df <- df[nov_idx, , drop = FALSE]
  nov_v_df$membership_role <- rep("Seed_Query_Voucher", nrow(nov_v_df))
  sib_frames <- list()
  for (eo in eval_outs) {
    if (length(eo$sib_idx) > 0L) {
      sf <- df[eo$sib_idx, , drop = FALSE]
      sf$novel_entity_id <- rep(eo$eid, nrow(sf))
      sf$membership_role <- rep("CoDeme_Corroborated_Sibling", nrow(sf))
      sib_frames[[length(sib_frames) + 1L]] <- sf
    }
  }
  sib_df <- if (length(sib_frames) > 0L) do.call(rbind, sib_frames) else nov_v_df[0L, , drop = FALSE]
  if ("catalogNumber" %in% names(nov_v_df) && nrow(nov_v_df) > 1L) {
    pid_n <- if ("plant_individual_id" %in% names(nov_v_df)) suppressWarnings(as.integer(nov_v_df$plant_individual_id)) else rep(0L, nrow(nov_v_df))
    has_osr <- if ("open_set_novelty_p" %in% names(nov_v_df)) is.finite(suppressWarnings(as.numeric(nov_v_df$open_set_novelty_p))) else rep(FALSE, nrow(nov_v_df))
    nov_v_df <- nov_v_df[order(!has_osr, ifelse(is.na(pid_n), 9999L, pid_n)), , drop = FALSE]
    nov_v_df <- nov_v_df[!duplicated(toupper(trimws(as.character(nov_v_df$catalogNumber)))), , drop = FALSE]
  }
  m_idx <- match(nov_v_df$novel_entity_id, ent_df$novel_entity_id)
  nov_v_df$recommended_rank <- ent_df$recommended_rank[m_idx]
  nov_v_df$target_parent_or_sister <- ent_df$target_parent_or_sister[m_idx]
  nov_v_df$consensus_fraction <- ent_df$consensus_fraction[m_idx]
  nov_v_df$candidate_type_note <- ent_df$candidate_type_note[m_idx]
  list(entity_summary = ent_df, voucher_details = nov_v_df, codeme_siblings = sib_df)
}
