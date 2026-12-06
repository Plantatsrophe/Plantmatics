if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: scripts/analysis/step07_infraspecific_unify_utils.R
# Sister-Variety ICN Priority Merging, Stage 6A <-> Stage 6B Cluster Unification,
# Pure Forma Polymorphism Auditing, and Calibrated Varietal Dichotomous Key Export.
# Pure POSIX ERE compliant (zero Perl escapes).
# ==============================================================================

merge_overlapping_sister_varieties_by_priority <- function(df, audit_df, res_list, seed = 42L) {
  if (nrow(audit_df) < 2L) return(audit_df)
  pass_idx <- which(audit_df$taxonomic_verdict %in% c("Resurrect_as_Distinct_Species", "Recognize_Valid_Variety"))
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
          audit_df$taxonomic_verdict[i_young] <- "Retain_in_Synonymy"
          audit_df$merged_into_priority_concept[i_young] <- audit_df$recommended_packera_var_name[i_elder]
          prev_m <- audit_df$merged_heterotypic_synonyms[i_elder]
          audit_df$merged_heterotypic_synonyms[i_elder] <- if (nzchar(prev_m)) paste(prev_m, audit_df$canonical_concept[i_young], sep = "; ") else audit_df$canonical_concept[i_young]
        }
        next
      }

      # Mutual OOF CDA recall + edaphic overlap between sister varieties
      lin_sis <- rep(NA_character_, nrow(df))
      lin_sis[ia] <- "Elder_Concept"; lin_sis[ib] <- "Younger_Concept"
      oof_sis <- if (exists("run_candidate_lineage_oof_cda", mode = "function")) {
        run_candidate_lineage_oof_cda(df, lin_sis, morph_cols = unique(c(pd_e$feat_cols, pd_y$feat_cols)), seed = seed)
      } else list(available = FALSE, recall_by_lin = c(Elder_Concept = NA_real_, Younger_Concept = NA_real_))
      mut_rec <- if (isTRUE(oof_sis$available) && all(is.finite(oof_sis$recall_by_lin))) min(oof_sis$recall_by_lin) else 0.0

      pw_s <- data.frame(lineage_a = "Elder_Concept", lineage_b = "Younger_Concept", stringsAsFactors = FALSE)
      pw_e <- if (exists("augment_pairwise_niche_and_pheno", mode = "function")) augment_pairwise_niche_and_pheno(df, lin_sis, pw_s) else pw_s
      mut_de <- if ("d_edaph" %in% names(pw_e)) as.numeric(pw_e$d_edaph[1L]) else NA_real_
      mut_gap <- if ("min_interlineage_gap_km" %in% names(pw_e)) as.numeric(pw_e$min_interlineage_gap_km[1L]) else NA_real_

      if (isTRUE(oof_sis$available) && is.finite(mut_rec) && (mut_rec < 0.75) &&
          (!is.finite(mut_de) || mut_de >= 0.50) && (!is.finite(mut_gap) || mut_gap < 150.0)) {
        dropped[i_young] <- TRUE
        audit_df$taxonomic_verdict[i_young] <- "Retain_in_Synonymy"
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
  val_6b <- which(audit_6b_df$taxonomic_verdict %in% c("Resurrect_as_Distinct_Species", "Recognize_Valid_Variety"))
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
      diag_6a_df$recommended_rank[ri] <- if (v_call == "Resurrect_as_Distinct_Species") "Distinct_Species_Candidate" else "Formal_Subspecies_or_Variety"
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

build_validated_varietal_dichotomous_key_md <- function(df, audit_df, res_list, focal_taxon) {
  val_idx <- which(audit_df$taxonomic_verdict %in% c("Resurrect_as_Distinct_Species", "Recognize_Valid_Variety"))
  if (length(val_idx) == 0L) return("")

  p_parts <- strsplit(trimws(focal_taxon), "[[:space:]]+")[[1L]]
  p_ep <- if (length(p_parts) >= 2L) p_parts[2L] else "typica"
  aut_lbl <- sprintf("%s var. %s", focal_taxon, p_ep)

  # Assign each voucher to its strongest validated concept or sensu stricto baseline
  grp_vec <- rep(NA_character_, nrow(df))
  for (bi in val_idx) {
    cid_b <- audit_df$concept_id[bi]
    pd_b <- res_list[[cid_b]]$plot_data
    if (!is.null(pd_b)) {
      if (any(is.na(grp_vec[pd_b$idx_ss]))) grp_vec[pd_b$idx_ss[is.na(grp_vec[pd_b$idx_ss])]] <- aut_lbl
      grp_vec[pd_b$idx_cand] <- audit_df$recommended_packera_var_name[bi]
    }
  }
  taxa_ord <- c(aut_lbl, unique(audit_df$recommended_packera_var_name[val_idx]))
  taxa_ord <- taxa_ord[taxa_ord %in% unique(stats::na.omit(grp_vec))]
  if (length(taxa_ord) < 2L) return("")

  k_tbl <- if (exists("build_dichotomous_key_table", mode = "function")) build_dichotomous_key_table(df, grp_vec) else data.frame()
  if (nrow(k_tbl) == 0L) return("")

  pretty_tr <- function(tn) {
    if (exists(".pretty_s06_axis_label", mode = "function")) return(.pretty_s06_axis_label(tn))
    gsub("_+", " ", tn)
  }

  lines <- c(sprintf("### Calibrated Indented Key to Validated Taxa in *%s*", focal_taxon), "")
  rem_taxa <- taxa_ord
  step_num <- 1L
  while (length(rem_taxa) >= 2L) {
    # Split off the taxon with the most extreme median on the top separating character among `rem_taxa`
    sub_mask <- !is.na(grp_vec) & (grp_vec %in% rem_taxa)
    best_tr <- as.character(k_tbl$trait_name[1L])
    best_gap <- -Inf; best_tx <- rem_taxa[length(rem_taxa)]; best_dir_hi <- TRUE; cut_val <- 0.0
    for (tr in utils::head(as.character(k_tbl$trait_name), 8L)) {
      vv <- suppressWarnings(as.numeric(df[[tr]]))
      meds <- vapply(rem_taxa, function(tx) { x <- vv[sub_mask & grp_vec == tx]; x <- x[is.finite(x)]; if (length(x) >= 2L) stats::median(x) else NA_real_ }, numeric(1L))
      if (sum(is.finite(meds)) < 2L) next
      s_all <- stats::sd(vv[sub_mask & is.finite(vv)])
      if (!is.finite(s_all) || s_all < 1e-6) next
      ord_m <- order(meds)
      g_lo <- (meds[ord_m[2L]] - meds[ord_m[1L]]) / s_all
      g_hi <- (meds[ord_m[length(ord_m)]] - meds[ord_m[length(ord_m) - 1L]]) / s_all
      if (g_hi >= g_lo && g_hi > best_gap) {
        best_gap <- g_hi; best_tr <- tr; best_tx <- rem_taxa[ord_m[length(ord_m)]]
        best_dir_hi <- TRUE; cut_val <- 0.5 * (meds[ord_m[length(ord_m)]] + meds[ord_m[length(ord_m) - 1L]])
      } else if (g_lo > best_gap) {
        best_gap <- g_lo; best_tr <- tr; best_tx <- rem_taxa[ord_m[1L]]
        best_dir_hi <- FALSE; cut_val <- 0.5 * (meds[ord_m[2L]] + meds[ord_m[1L]])
      }
    }
    vv_b <- suppressWarnings(as.numeric(df[[best_tr]]))
    vx <- vv_b[!is.na(grp_vec) & grp_vec == best_tx & is.finite(vv_b)]
    vo <- vv_b[!is.na(grp_vec) & (grp_vec %in% setdiff(rem_taxa, best_tx)) & is.finite(vv_b)]
    qx <- stats::quantile(vx, c(0.25, 0.50, 0.75), na.rm = TRUE)
    qo <- stats::quantile(vo, c(0.25, 0.50, 0.75), na.rm = TRUE)
    indent <- paste(rep("  ", step_num - 1L), collapse = "")
    op_a <- if (best_dir_hi) ">=" else "<="
    op_b <- if (best_dir_hi) "<" else ">"
    tr_lbl <- pretty_tr(best_tr)
    lines <- c(
      lines,
      sprintf("%s%d. %s typically %s %.2f (median %.2f, IQR %.2f to %.2f) ... **%s**",
              indent, step_num, tr_lbl, op_a, cut_val, qx[2L], qx[1L], qx[3L], best_tx)
    )
    rem_taxa <- setdiff(rem_taxa, best_tx)
    if (length(rem_taxa) == 1L) {
      lines <- c(
        lines,
        sprintf("%s%d'. %s typically %s %.2f (median %.2f, IQR %.2f to %.2f) ... **%s**",
                indent, step_num, tr_lbl, op_b, cut_val, qo[2L], qo[1L], qo[3L], rem_taxa[1L])
      )
    } else {
      lines <- c(
        lines,
        sprintf("%s%d'. %s typically %s %.2f (IQR %.2f to %.2f) ... go to %d",
                indent, step_num, tr_lbl, op_b, cut_val, qo[1L], qo[3L], step_num + 1L)
      )
    }
    step_num <- step_num + 1L
  }
  paste(lines, collapse = "\n")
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
  nw_c <- if (nrow(full_c) >= 2L && exists("packera_mclapply", mode = "function") && exists("resolve_packera_workers", mode = "function")) resolve_packera_workers(64L, nrow(full_c)) else 1L
  c_outs <- if (nw_c > 1L) packera_mclapply(seq_len(nrow(full_c)), eval_c, mc.cores = nw_c, mc.preschedule = FALSE) else lapply(seq_len(nrow(full_c)), eval_c)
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
  surv_names <- c(audit_df$recommended_packera_var_name[audit_df$taxonomic_verdict == "Recognize_Valid_Variety"],
                  full_c$basionym_name[match(audit_df$concept_id[audit_df$taxonomic_verdict == "Resurrect_as_Distinct_Species"], full_c$concept_id)])
  det_all <- if (length(det_rows) > 0L) do.call(rbind, det_rows) else data.frame()
  if (nrow(det_all) > 0L) {
    det_all <- det_all[det_all$recommended_infraspecific_taxon %in% surv_names, , drop = FALSE]
    if (nrow(det_all) > 0L) {
      det_all <- det_all[order(-det_all$posterior_prob), , drop = FALSE]
      det_all <- det_all[!duplicated(paste(det_all$catalogNumber, det_all$plant_individual_id, sep = "||")), , drop = FALSE]
    }
  }
  key_all <- if (length(key_rows) > 0L) do.call(rbind, key_rows) else data.frame()
  key_md <- build_validated_varietal_dichotomous_key_md(df_eval, audit_df, res_list, focal_taxon)

  .write_csv_atomic_s06d(audit_df, file.path(out_reports, "historical_infraspecific_audit.csv"))
  if (nrow(key_all) > 0L) .write_csv_atomic_s06d(key_all, file.path(out_reports, "historical_infraspecific_key_traits.csv"))
  if (nrow(det_all) > 0L) .write_csv_atomic_s06d(det_all, file.path(out_reports, "curatorial_infraspecific_determinations.csv")) else unlink(file.path(out_reports, "curatorial_infraspecific_determinations.csv"))
  if (nzchar(key_md)) {
    dir.create(out_reports, recursive = TRUE, showWarnings = FALSE)
    writeLines(key_md, con = file.path(out_reports, "varietal_dichotomous_key.md"))
  } else unlink(file.path(out_reports, "varietal_dichotomous_key.md"))

  if (exists("render_infraspecific_resurrection_png", mode = "function")) {
    slug <- gsub("[^A-Za-z0-9]+", "_", trimws(focal_taxon))
    tryCatch(
      render_infraspecific_resurrection_png(
        df_eval, audit_df, res_list, key_all, focal_taxon,
        file.path(out_figs, sprintf("Figure_Infraspecific_Resurrection_%s.png", slug))
      ),
      error = function(e) message(sprintf("[Stage 06B Figure Note] %s", conditionMessage(e)))
    )
  }
  list(diag_6a = diag_6a_df, audit_6b = audit_df, key_md = key_md)
}
