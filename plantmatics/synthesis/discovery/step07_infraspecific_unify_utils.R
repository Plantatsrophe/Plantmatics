if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/synthesis/discovery/step07_infraspecific_unify_utils.R
# Sister-Variety ICN Priority Merging, Stage 6A <-> Stage 6B Cluster Unification,
# Pure Forma Polymorphism Auditing, and Calibrated Varietal Dichotomous Key Export.
# Pure POSIX ERE compliant (zero Perl escapes).
# ==============================================================================

.S06B_SPECIES_VERDICTS <- c("Resurrect_as_Distinct_Species", "Elevate_to_Distinct_Species")
.S06B_VARIETY_VERDICTS <- c("Retain_Recognized_Variety", "Resurrect_as_Valid_Variety", "Recognize_Valid_Variety")
.S06B_PASS_VERDICTS <- c(.S06B_SPECIES_VERDICTS, .S06B_VARIETY_VERDICTS)

.s06b_synonymize_verdict_for_row <- function(audit_df, idx) {
  cur_st <- if ("current_taxonomic_status" %in% names(audit_df)) as.character(audit_df$current_taxonomic_status[idx]) else ""
  if (grepl("^Currently_Recognized", cur_st)) "Reduce_to_Synonymy" else "Retain_in_Synonymy"
}

merge_overlapping_sister_varieties_by_priority <- function(df, audit_df, res_list, seed = 42L) {
  if (nrow(audit_df) < 2L) return(audit_df)
  pass_idx <- which(audit_df$taxonomic_verdict %in% .S06B_PASS_VERDICTS)
  if (length(pass_idx) < 2L) return(audit_df)

  # Sort passing concepts by earliest ICN publication_year (tie-break by n_cand_anchors desc)
  yr_ord <- ifelse(is.finite(audit_df$publication_year[pass_idx]), audit_df$publication_year[pass_idx], 9999L)
  ord <- pass_idx[order(yr_ord, -audit_df$n_cand_anchors[pass_idx], audit_df$concept_id[pass_idx])]

  dropped <- logical(nrow(audit_df))
  for (ii in seq_len(length(ord) - 1L)) {
    i_elder <- ord[ii]
    if (dropped[i_elder]) next
    cid_e <- audit_df$concept_id[i_elder]
    pd_e <- res_list[[cid_e]]$plot_data
    if (is.null(pd_e)) next

    for (jj in (ii + 1L):length(ord)) {
      i_young <- ord[jj]
      if (dropped[i_young]) next
      cid_y <- audit_df$concept_id[i_young]
      pd_y <- res_list[[cid_y]]$plot_data
      if (is.null(pd_y)) next

      ia <- setdiff(pd_e$idx_cand, pd_y$idx_cand)
      ib <- setdiff(pd_y$idx_cand, pd_e$idx_cand)
      if (length(ia) < 5L || length(ib) < 5L) {
        # High direct voucher overlap (> 50%) implies identical concept pool
        ov_f <- length(intersect(pd_e$idx_cand, pd_y$idx_cand)) / max(1L, min(length(pd_e$idx_cand), length(pd_y$idx_cand)))
        if (ov_f >= 0.50) {
          dropped[i_young] <- TRUE
          audit_df$taxonomic_verdict[i_young] <- .s06b_synonymize_verdict_for_row(audit_df, i_young)
          audit_df$merged_into_priority_concept[i_young] <- audit_df$recommended_packera_var_name[i_elder]
          prev_m <- audit_df$merged_heterotypic_synonyms[i_elder]
          audit_df$merged_heterotypic_synonyms[i_elder] <- if (nzchar(prev_m)) paste(prev_m, audit_df$canonical_concept[i_young], sep = "; ") else audit_df$canonical_concept[i_young]
        }
        next
      }

      # Mutual OOF Mondrian conformal & Zapata-Jimenez tolerance + edaphic overlap between sister varieties
      lin_sis <- rep(NA_character_, nrow(df))
      lin_sis[ia] <- "Elder_Concept"; lin_sis[ib] <- "Younger_Concept"
      oof_sis <- if (exists("run_candidate_lineage_oof_cda", mode = "function")) {
        run_candidate_lineage_oof_cda(df, lin_sis, morph_cols = unique(c(pd_e$feat_cols, pd_y$feat_cols)), seed = seed)
      } else list(available = FALSE, recall_by_lin = c(Elder_Concept = NA_real_, Younger_Concept = NA_real_))
      mut_rec <- if (isTRUE(oof_sis$available) && all(is.finite(oof_sis$recall_by_lin))) min(oof_sis$recall_by_lin) else 0.0
      mut_sing <- if (isTRUE(oof_sis$available) && !is.null(oof_sis$conformal_singleton_by_lin) && all(is.finite(oof_sis$conformal_singleton_by_lin))) min(oof_sis$conformal_singleton_by_lin) else mut_rec
      mut_zj <- if (isTRUE(oof_sis$available) && is.data.frame(oof_sis$pair_df) && nrow(oof_sis$pair_df) >= 1L && "zj_multivar_tol_sep" %in% names(oof_sis$pair_df)) as.numeric(oof_sis$pair_df$zj_multivar_tol_sep[1L]) else NA_real_
      mut_dm_p <- if (isTRUE(oof_sis$available) && is.data.frame(oof_sis$pair_df) && nrow(oof_sis$pair_df) >= 1L && "morph_deme_perm_p" %in% names(oof_sis$pair_df)) as.numeric(oof_sis$pair_df$morph_deme_perm_p[1L]) else NA_real_
      sis_dist <- (is.finite(mut_sing) && mut_sing >= 0.70) || (is.finite(mut_zj) && mut_zj > 0.0 && is.finite(mut_sing) && mut_sing >= 0.60)

      pw_s <- data.frame(lineage_a = "Elder_Concept", lineage_b = "Younger_Concept", stringsAsFactors = FALSE)
      pw_e <- if (exists("augment_pairwise_niche_and_pheno", mode = "function")) augment_pairwise_niche_and_pheno(df, lin_sis, pw_s) else pw_s
      mut_de <- if ("d_edaph" %in% names(pw_e)) as.numeric(pw_e$d_edaph[1L]) else NA_real_
      mut_gap <- if ("min_interlineage_gap_km" %in% names(pw_e)) as.numeric(pw_e$min_interlineage_gap_km[1L]) else NA_real_

      is_y_cur <- ("current_taxonomic_status" %in% names(audit_df)) && grepl("^Currently_Recognized", as.character(audit_df$current_taxonomic_status[i_young]))
      can_merge <- if (is_y_cur) {
        isTRUE(oof_sis$available) && is.finite(mut_sing) && (mut_sing < 0.25) && is.finite(mut_rec) && (mut_rec < 0.65) &&
          (!is.finite(mut_dm_p) || mut_dm_p >= 0.05) && (!is.finite(mut_de) || mut_de >= 0.50) && (!is.finite(mut_gap) || mut_gap < 100.0)
      } else {
        isTRUE(oof_sis$available) && !sis_dist && (!is.finite(mut_de) || mut_de >= 0.50) && (!is.finite(mut_gap) || mut_gap < 150.0)
      }
      if (can_merge) {
        dropped[i_young] <- TRUE
        audit_df$taxonomic_verdict[i_young] <- .s06b_synonymize_verdict_for_row(audit_df, i_young)
        audit_df$merged_into_priority_concept[i_young] <- audit_df$recommended_packera_var_name[i_elder]
        prev_m <- audit_df$merged_heterotypic_synonyms[i_elder]
        audit_df$merged_heterotypic_synonyms[i_elder] <- if (nzchar(prev_m)) paste(prev_m, audit_df$canonical_concept[i_young], sep = "; ") else audit_df$canonical_concept[i_young]
      }
    }
  }
  audit_df
}

unify_stage6a_and_stage6b_lineages <- function(df, lin_vec_6a, ss_lin_6a, diag_6a_df, audit_6b_df, res_list) {
  if (nrow(diag_6a_df) == 0L || nrow(audit_6b_df) == 0L) {
    return(list(diag_6a = diag_6a_df, audit_6b = audit_6b_df))
  }
  val_6b <- which(audit_6b_df$taxonomic_verdict %in% .S06B_PASS_VERDICTS)
  if (length(val_6b) == 0L) return(list(diag_6a = diag_6a_df, audit_6b = audit_6b_df))

  cat_v <- .nz_infra(df$catalogNumber)
  claimed_6b <- character(0)
  for (ri in seq_len(nrow(diag_6a_df))) {
    g6 <- as.character(diag_6a_df$candidate_lineage[ri])
    if (!nzchar(g6) || identical(g6, ss_lin_6a)) next
    idx_6a <- which(!is.na(lin_vec_6a) & lin_vec_6a == g6)
    if (length(idx_6a) == 0L) next
    cats_6a <- unique(cat_v[idx_6a])

    best_j <- NA_integer_; best_score <- -1.0
    for (bi in val_6b) {
      cid_b <- audit_6b_df$concept_id[bi]
      if (cid_b %in% claimed_6b) next
      pd_b <- res_list[[cid_b]]$plot_data
      if (is.null(pd_b)) next
      hi_pu <- pd_b$idx_usym[is.finite(pd_b$prob_cand[pd_b$idx_usym]) & pd_b$prob_cand[pd_b$idx_usym] >= 0.85]
      idx_6b <- unique(c(pd_b$idx_cand, hi_pu))
      ov_prop <- length(intersect(idx_6a, idx_6b)) / max(1L, min(length(idx_6a), length(idx_6b)))
      has_type_match <- length(pd_b$cand_type_cats) > 0L && any(pd_b$cand_type_cats %in% cats_6a)
      sc <- (if (has_type_match) 2.0 else 0.0) + ov_prop
      if ((has_type_match || ov_prop >= 0.65) && sc > best_score) {
        best_score <- sc; best_j <- bi
      }
    }

    if (!is.na(best_j)) {
      claimed_6b <- c(claimed_6b, audit_6b_df$concept_id[best_j])
      rec_nm <- audit_6b_df$recommended_packera_var_name[best_j]
      v_call <- audit_6b_df$taxonomic_verdict[best_j]
      diag_6a_df$available_basionym[ri] <- rec_nm
      diag_6a_df$recommended_rank[ri] <- if (v_call %in% .S06B_SPECIES_VERDICTS) "Distinct_Species_Candidate" else "Formal_Subspecies_or_Variety"
      audit_6b_df$matched_stage6a_ecotype[best_j] <- g6
    }
  }
  list(diag_6a = diag_6a_df, audit_6b = audit_6b_df)
}

audit_sporadic_formae_r <- function(df, concepts_df, vhc_df, focal_taxon) {
  f_sub <- if (nrow(concepts_df) > 0L && "concept_eval_tier" %in% names(concepts_df)) {
    concepts_df[.nz_infra(concepts_df$concept_eval_tier) == "Sporadic_Forma_Polymorphism", , drop = FALSE]
  } else data.frame()
  if (nrow(f_sub) == 0L) return(data.frame())

  cat_v <- .nz_infra(df$catalogNumber)
  rad_v <- if ("radiate_head_fraction" %in% names(df)) suppressWarnings(as.numeric(df$radiate_head_fraction)) else rep(NA_real_, nrow(df))
  mel_v <- if ("phyllary_tip_melanism_l" %in% names(df)) suppressWarnings(as.numeric(df$phyllary_tip_melanism_l)) else rep(NA_real_, nrow(df))
  rows_f <- list()
  for (i in seq_len(nrow(f_sub))) {
    cid <- as.character(f_sub$concept_id[i])
    cats_f <- if (nrow(vhc_df) > 0L) unique(.nz_infra(vhc_df$catalogNumber[.nz_infra(vhc_df$concept_id) == cid])) else character(0)
    idx_f <- which(cat_v %in% cats_f)
    rows_f[[length(rows_f) + 1L]] <- data.frame(
      concept_id = cid,
      parent_species = focal_taxon,
      forma_name = as.character(f_sub$canonical_concept[i]),
      basionym_name = .nz_infra(f_sub$basionym_name[i]),
      n_vouchers_in_cohort = length(unique(cat_v[idx_f])),
      n_type_vouchers = sum(nzchar(unlist(strsplit(.nz_infra(f_sub$type_catalog_numbers[i]), ";", fixed = TRUE)))),
      median_radiate_fraction = if (any(is.finite(rad_v[idx_f]))) round(stats::median(rad_v[idx_f], na.rm = TRUE), 3) else NA_real_,
      median_phyllary_melanism_l = if (any(is.finite(mel_v[idx_f]))) round(stats::median(mel_v[idx_f], na.rm = TRUE), 2) else NA_real_,
      polymorphism_disposition = "Retain_in_Synonymy_Sporadic_Intrapopulational_Forma",
      stringsAsFactors = FALSE
    )
  }
  do.call(rbind, rows_f)
}

build_validated_varietal_dichotomous_key_md <- function(df, audit_df, res_list, focal_taxon, det_df = NULL) {
  if (!exists("build_validated_varietal_dichotomous_key_md_fsus", mode = "function")) {
    if (file.exists("plantmatics/synthesis/discovery/step07_fsus_key_bridge.R")) source("plantmatics/synthesis/discovery/step07_fsus_key_bridge.R")
  }
  if (exists("build_validated_varietal_dichotomous_key_md_fsus", mode = "function")) {
    return(build_validated_varietal_dichotomous_key_md_fsus(df, audit_df, res_list, focal_taxon, det_df = det_df))
  }
  ""
}

run_stage06b_historical_resurrection <- function(df, lin_res_6a, diag_6a_df, focal_taxon, out_reports, out_figs, db_path = NULL) {
  loaded <- load_historical_concepts_and_links_r(focal_taxon, db_path = db_path)
  concepts_df <- loaded$concepts
  vhc_df <- loaded$vhc
  if (nrow(concepts_df) == 0L) {
    return(list(diag_6a = diag_6a_df, audit_6b = data.frame(), key_md = ""))
  }

  df_eval <- supplement_transcontinental_ss_anchors_r(df, focal_taxon, db_path = db_path)
  full_c <- concepts_df[.nz_infra(concepts_df$concept_eval_tier) != "Sporadic_Forma_Polymorphism", , drop = FALSE]
  forma_df <- audit_sporadic_formae_r(df_eval, concepts_df, vhc_df, focal_taxon)
  if (nrow(forma_df) > 0L) .write_csv_atomic_s06d(forma_df, file.path(out_reports, "forma_polymorphism_audit.csv"))

  if (nrow(full_c) == 0L) {
    return(list(diag_6a = diag_6a_df, audit_6b = data.frame(), key_md = ""))
  }

  base_mc <- select_stage06b_multiorgan_features(df_eval, seq_len(nrow(df_eval)))
  eval_c <- function(i) {
    crow <- full_c[i, , drop = FALSE]; cid <- as.character(crow$concept_id[1L])
    pu_p <- build_concept_pu_partition(df_eval, crow, vhc_df, focal_taxon, morph_cols = base_mc)
    list(cid = cid, ev = evaluate_single_historical_concept_r(df_eval, crow, pu_p, focal_taxon, seed = 42L + i))
  }
  nw_c <- if (nrow(full_c) >= 2L && exists("plantmatics_par_lapply", mode = "function") && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(64L, nrow(full_c)) else 1L
  c_outs <- if (nw_c > 1L) plantmatics_par_lapply(seq_len(nrow(full_c)), eval_c, mc.cores = nw_c, mc.preschedule = FALSE) else lapply(seq_len(nrow(full_c)), eval_c)
  res_list <- list(); audit_rows <- list(); key_rows <- list(); det_rows <- list()
  for (co in c_outs) {
    ev <- co$ev; res_list[[co$cid]] <- ev; audit_rows[[length(audit_rows) + 1L]] <- ev$audit_row
    if (nrow(ev$key_df) > 0L) key_rows[[length(key_rows) + 1L]] <- ev$key_df
    if (nrow(ev$det_df) > 0L) det_rows[[length(det_rows) + 1L]] <- ev$det_df
  }

  audit_df <- do.call(rbind, audit_rows)
  audit_df <- merge_overlapping_sister_varieties_by_priority(df_eval, audit_df, res_list)
  uni <- unify_stage6a_and_stage6b_lineages(df, lin_res_6a$lineage, lin_res_6a$ss_lineage, diag_6a_df, audit_df, res_list)
  diag_6a_df <- uni$diag_6a; audit_df <- uni$audit_6b

  # Filter curatorial determinations strictly to concepts surviving priority merger
  surv_names <- c(audit_df$recommended_packera_var_name[audit_df$taxonomic_verdict %in% .S06B_VARIETY_VERDICTS],
                  full_c$basionym_name[match(audit_df$concept_id[audit_df$taxonomic_verdict %in% .S06B_SPECIES_VERDICTS], full_c$concept_id)])
  det_all <- if (length(det_rows) > 0L) do.call(rbind, det_rows) else data.frame()
  if (nrow(det_all) > 0L) {
    det_all <- det_all[det_all$recommended_infraspecific_taxon %in% surv_names, , drop = FALSE]
    if (nrow(det_all) > 0L) {
      det_all <- det_all[order(-det_all$posterior_prob), , drop = FALSE]
      det_all <- det_all[!duplicated(paste(det_all$catalogNumber, det_all$plant_individual_id, sep = "||")), , drop = FALSE]
    }
  }
  key_all <- if (length(key_rows) > 0L) do.call(rbind, key_rows) else data.frame()
  key_md <- build_validated_varietal_dichotomous_key_md(df_eval, audit_df, res_list, focal_taxon, det_df = det_all)

  .write_csv_atomic_s06d(audit_df, file.path(out_reports, "historical_infraspecific_audit.csv"))
  if (nrow(key_all) > 0L) .write_csv_atomic_s06d(key_all, file.path(out_reports, "historical_infraspecific_key_traits.csv"))
  if (nrow(det_all) > 0L) .write_csv_atomic_s06d(det_all, file.path(out_reports, "curatorial_infraspecific_determinations.csv")) else unlink(file.path(out_reports, "curatorial_infraspecific_determinations.csv"))
  if (nzchar(key_md)) {
    dir.create(out_reports, recursive = TRUE, showWarnings = FALSE)
    writeLines(key_md, con = file.path(out_reports, "varietal_dichotomous_key.md"))
  } else unlink(file.path(out_reports, "varietal_dichotomous_key.md"))

  skip_figs_6b <- identical(Sys.getenv("PLANTMATICS_SKIP_FIGURES", ""), "1") || identical(Sys.getenv("PLANTMATICS_SKIP_FIGURES", ""), "1")
  if (!skip_figs_6b && exists("render_infraspecific_resurrection_png", mode = "function")) {
    slug <- gsub("[^A-Za-z0-9]+", "_", trimws(focal_taxon))
    tryCatch(
      render_infraspecific_resurrection_png(
        df_eval, audit_df, res_list, key_all, focal_taxon,
        file.path(out_figs, sprintf("Figure_Infraspecific_Resurrection_%s.png", slug))
      ),
      error = function(e) message(sprintf("[Stage 06B Figure Note] %s", conditionMessage(e)))
    )
  }
  list(diag_6a = diag_6a_df, audit_6b = audit_df, key_md = key_md, det_df = det_all)
}
