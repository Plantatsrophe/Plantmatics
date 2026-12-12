if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/synthesis/discovery/step07_novel_query_utils.R
# Open-Set Taxonomic Evaluation for Putative Novel Queries (Packera sp. nov.)
# following Vieites et al. (2009), Padial et al. (2010), and Malinsky et al. (2018):
#   - Candidate_Novel_Species_CCS (>= 2 independent divergent lines of evidence)
#   - Unconfirmed_Candidate_Species_UCS (single-stream or pending morph/eco audit)
#   - Conspecific_Morphological_Match (nested within a described congener & NOT open-set rejected)
# ==============================================================================

.nq_chr <- function(df, cols, n) {
  for (col in cols) {
    if (col %in% names(df)) {
      s <- trimws(as.character(df[[col]]))
      s[is.na(s) | toupper(s) %in% c("", "NA", "NAN", "NONE", "NULL")] <- ""
      if (any(nzchar(s))) return(s)
    }
  }
  rep("", n)
}

.nq_num <- function(df, cols, n) {
  for (col in cols) {
    if (col %in% names(df)) {
      v <- suppressWarnings(as.numeric(df[[col]]))
      if (any(is.finite(v))) return(v)
    }
  }
  rep(NA_real_, n)
}

.nq_bool <- function(df, cols, n) {
  for (col in cols) {
    if (col %in% names(df)) {
      x <- df[[col]]
      if (is.logical(x)) return(!is.na(x) & x)
      if (is.numeric(x) || is.integer(x)) return(!is.na(x) & is.finite(x) & x != 0)
      sx <- tolower(trimws(as.character(x)))
      return(!is.na(sx) & (sx %in% c("true", "1", "t", "yes")))
    }
  }
  rep(FALSE, n)
}

evaluate_step07_novel_query_vouchers <- function(df, mv = NULL) {
  if (is.null(df) || !is.data.frame(df) || nrow(df) == 0L) return(df)
  n <- nrow(df)
  sp_v <- .nq_chr(df, "species_standardized", n)
  cs_v <- .nq_chr(df, "concept_synonymy_status", n)
  raw_v <- .nq_chr(df, "species_raw", n)
  is_nov <- (cs_v == "Putative_Novel_Query") |
    (tolower(sp_v) == "packera sp. nov.") |
    grepl("(^|[^A-Za-z])(sp\\.?[[:space:]]*nov\\.?|nov\\.?[[:space:]]*sp\\.?)([^A-Za-z]|$)", raw_v, ignore.case = TRUE)
  if (!any(is_nov)) return(df)

  min_d2 <- .nq_num(df, "min_congener_mahal_d2", n)
  min_tx <- .nq_chr(df, "min_congener_taxon", n)
  osr_df <- .nq_num(df, c("open_set_df", "osr_df"), n); osr_df[!is.finite(osr_df) | osr_df < 1.0] <- 5.0
  osr_p <- .nq_num(df, c("open_set_novelty_p", "osr_p_value"), n)
  cda_tx <- .nq_chr(df, "cda_predicted_taxon", n)
  cda_p <- .nq_num(df, "cda_posterior_prob", n)
  ed_z <- .nq_num(df, "edaphic_z_score", n)
  nb_z <- .nq_num(df, "nearest_type_basionym_edaphic_z", n)
  ed_z <- ifelse(is.finite(ed_z) & abs(ed_z) > 1e-9, ed_z, nb_z)
  d_ed <- .nq_num(df, c("edaphic_schoener_d", "edaphic_niche_overlap_d"), n)

  g_qc <- .nq_bool(df, "geno_quality_pass", n)
  g_adm <- .nq_bool(df, "is_geno_admixed", n)
  g_pred <- .nq_chr(df, "geno_predicted_taxon", n)
  g_prob <- .nq_num(df, "geno_posterior_prob", n)
  g_hyb <- .nq_chr(df, c("hybrid_generation_class", "geno_hybrid_class"), n)
  g_gdi <- .nq_num(df, "coalescent_gdi", n)
  g_coanc <- .nq_chr(df, "coancestry_cluster", n)
  g_sister <- .nq_chr(df, "nearest_tree_sister_taxon", n)
  g_open_rej_col <- .nq_bool(df, "geno_open_set_rejected", n)
  g_coanc_excl_col <- .nq_bool(df, "geno_coancestry_exclusive", n)

  # Defense-in-depth unsupervised fineRADstructure coancestry cluster exclusivity check
  ref_coanc_clusters <- unique(g_coanc[!is_nov & g_qc & nzchar(g_coanc)])
  non_sp_tokens <- c("packera sp. nov.", "open_set_novel_lineage", "unknown")

  for (i in which(is_nov)) {
    # Retain verified hybrid calls from Stage 2 if contemporary admixture is documented
    if (g_qc[i] && (g_adm[i] || (g_hyb[i] %in% c("F1_Hybrid", "Contemporary_Hybrid_Backcross")))) {
      next
    }
    morph_out <- (is.finite(min_d2[i]) && min_d2[i] > stats::qchisq(0.95, df = osr_df[i])) ||
      (is.finite(osr_p[i]) && osr_p[i] < 0.05)
    eco_out <- (is.finite(ed_z[i]) && ed_z[i] > 2.0) || (is.finite(d_ed[i]) && d_ed[i] < 0.40)
    coanc_excl_i <- g_coanc_excl_col[i] ||
      (g_qc[i] && nzchar(g_coanc[i]) && length(ref_coanc_clusters) >= 1L && !(g_coanc[i] %in% ref_coanc_clusters))
    has_g <- g_qc[i] && (nzchar(g_pred[i]) || is.finite(g_gdi[i]) || nzchar(g_hyb[i]) || nzchar(g_coanc[i]) || g_open_rej_col[i])
    geno_open_rej <- g_open_rej_col[i] || coanc_excl_i ||
      (g_hyb[i] == "Divergent_NonHybrid_Lineage") ||
      (tolower(g_pred[i]) == "open_set_novel_lineage")
    geno_div <- has_g && !g_adm[i] && (
      geno_open_rej ||
      (is.finite(g_gdi[i]) && g_gdi[i] > 0.70) ||
      (is.finite(g_prob[i]) && g_prob[i] < 0.70)
    )
    geno_match <- has_g && !g_adm[i] && !geno_div && !geno_open_rej &&
      nzchar(g_pred[i]) && !(tolower(g_pred[i]) %in% non_sp_tokens) &&
      is.finite(g_prob[i]) && (g_prob[i] >= 0.85)
    morph_match <- !morph_out && is.finite(min_d2[i]) && (min_d2[i] <= stats::qchisq(0.75, df = osr_df[i])) &&
      nzchar(cda_tx[i]) && !(tolower(cda_tx[i]) %in% non_sp_tokens) && is.finite(cda_p[i]) && (cda_p[i] >= 0.80)

    nearest_tx <- if (nzchar(g_sister[i]) && !(tolower(g_sister[i]) %in% non_sp_tokens)) g_sister[i]
      else if (nzchar(g_pred[i]) && !(tolower(g_pred[i]) %in% non_sp_tokens)) g_pred[i]
      else if (nzchar(min_tx[i]) && !(tolower(min_tx[i]) %in% non_sp_tokens)) min_tx[i]
      else if (nzchar(cda_tx[i]) && !(tolower(cda_tx[i]) %in% non_sp_tokens)) cda_tx[i]
      else "Unresolved_Congener"

    n_div <- as.integer(morph_out) + as.integer(eco_out) + as.integer(geno_div)
    ev_str <- sprintf(
      "OSR_d2=%s, nearest=%s, edaph_z=%s, geno=%s (p=%s, gdi=%s, coanc=%s, open_set_rej=%s)",
      ifelse(is.finite(min_d2[i]), sprintf("%.2f", min_d2[i]), "NA"),
      nearest_tx,
      ifelse(is.finite(ed_z[i]), sprintf("%.2f", ed_z[i]), "NA"),
      ifelse(nzchar(g_pred[i]), g_pred[i], "None"),
      ifelse(is.finite(g_prob[i]), sprintf("%.2f", g_prob[i]), "NA"),
      ifelse(is.finite(g_gdi[i]), sprintf("%.2f", g_gdi[i]), "NA"),
      ifelse(nzchar(g_coanc[i]), sprintf("%s[excl=%s]", g_coanc[i], ifelse(coanc_excl_i, "T", "F")), "None"),
      ifelse(geno_open_rej, "TRUE", "FALSE")
    )

    if (n_div >= 2L) {
      df$taxonomic_status_call[i] <- "Candidate_Novel_Species_CCS"
      df$taxonomic_treatment_broad[i] <- "Putative Novel Taxon"
      df$taxonomic_treatment_subtype[i] <- "Candidate_Novel_Species_CCS"
      df$synthesis_triage_priority[i] <- "CRITICAL"
      df$synthesis_triage_action[i] <- "Evaluate_Undescribed_Species_CCS"
      df$recommended_determination[i] <- sprintf("Packera sp. nov. [CCS; nearest: %s]", nearest_tx)
      df$synthesis_rationale[i] <- sprintf(
        "Open-Set Novel Query (Vieites et al. 2009 CCS): %d/3 independent streams reject described congeners (%s)",
        n_div, ev_str
      )
    } else if (geno_match || (!has_g && morph_match)) {
      match_tx <- if (geno_match) g_pred[i] else cda_tx[i]
      df$taxonomic_status_call[i] <- "Conspecific_Morphological_Match"
      df$taxonomic_treatment_broad[i] <- "Putative Novel Taxon"
      df$taxonomic_treatment_subtype[i] <- "Conspecific_Morphological_Match"
      df$synthesis_triage_priority[i] <- "HIGH"
      df$synthesis_triage_action[i] <- "Verify_Putative_Novel_Against_Matched_Taxon"
      df$recommended_determination[i] <- sprintf("Packera sp. nov. [Compare: %s]", match_tx)
      df$synthesis_rationale[i] <- sprintf(
        "Open-Set Novel Query (Conspecific Match): Putative novel voucher nests inside %s (%s); verify diagnostic traits before description",
        match_tx, ev_str
      )
    } else {
      df$taxonomic_status_call[i] <- "Unconfirmed_Candidate_Species_UCS"
      df$taxonomic_treatment_broad[i] <- "Putative Novel Taxon"
      df$taxonomic_treatment_subtype[i] <- "Unconfirmed_Candidate_Species_UCS"
      df$synthesis_triage_priority[i] <- "HIGH"
      df$synthesis_triage_action[i] <- if (geno_open_rej) "Evaluate_OpenSet_Genomic_Divergent_UCS" else "Review_Unconfirmed_Candidate_Species_UCS"
      df$recommended_determination[i] <- sprintf("Packera sp. nov. [UCS%s; nearest: %s]", ifelse(geno_open_rej, "-GenoDivergent", ""), nearest_tx)
      df$synthesis_rationale[i] <- sprintf(
        "Open-Set Novel Query (Vieites et al. 2009 UCS): %s (%s)",
        ifelse(geno_open_rej, "Open-set genomic rejection excludes sequenced reference anchors; pending morph/eco or missing-sister confirmation", "Putative undescribed voucher retained for targeted integrative testing"),
        ev_str
      )
    }
  }
  df
}
