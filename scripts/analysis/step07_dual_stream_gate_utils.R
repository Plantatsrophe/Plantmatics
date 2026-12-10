#!/usr/bin/env Rscript
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: scripts/analysis/step07_dual_stream_gate_utils.R
# Project: Plantmatics Species Delimitation & Morphometrics Pipeline (NCU)
# Description:
#   Stage 6 Blind Organismal Corroboration Gate for Stream B Spatial-Edaphic
#   Regimes (Locked Decision 2 & Locked Decision 5):
#   - Promotes a Stream B partition (G_eco) to candidate taxonomic lineage
#     ONLY when corroborated by >= 1 blind organismal barrier:
#       (a) Spatially blocked OOF morphological shrinkage-CDA accuracy above
#           chance AND deme-blocked morphological permutation p < 0.05,
#       (b) Hopkins circular anthesis shift >= 12 days at deme-perm p < 0.05,
#       (c) Disjoint cytotype ploidy barrier, OR
#       (d) Intraspecific coalescent gdi >= 0.20 (n >= 2 sequenced vouchers).
#   - Collector habitat_text_class is strictly EXCLUDED from taxonomic rank
#     promotion and reported solely as substrate_label_corroboration_p.
#   Pure POSIX ERE compliant (zero Perl escapes).
# ==============================================================================

.s06_ds_nz <- function(x) {
  if (is.null(x)) return(character(0))
  s <- trimws(as.character(x))
  s[is.na(s) | toupper(s) %in% c("", "NA", "NAN", "NONE", "NULL")] <- ""
  s
}

.compute_habitat_text_substrate_p <- function(df, grp_vec) {
  if (!("habitat_text_class" %in% names(df))) return(NA_real_)
  ht <- .s06_ds_nz(df$habitat_text_class)
  gv <- .s06_ds_nz(grp_vec)
  ok <- nzchar(gv) & nzchar(ht) & !(ht %in% c("Unrecorded", "Unclassified", "Insufficient_Habitat_Text"))
  if (sum(ok) < 6L) return(NA_real_)
  ct <- table(gv[ok], ht[ok])
  if (nrow(ct) < 2L || ncol(ct) < 2L) return(NA_real_)
  tryCatch(round(stats::fisher.test(ct, simulate.p.value = TRUE, B = 1000L)$p.value, 4), error = function(e) NA_real_)
}

evaluate_stream_b_biological_corroboration_r <- function(df, eco_vec, min_n = 5L, seed = 42L) {
  n <- nrow(df)
  ev <- ifelse(!is.na(eco_vec) & nzchar(.s06_ds_nz(eco_vec)), as.character(eco_vec), NA_character_)
  tb <- table(ev[!is.na(ev)])
  vg <- names(tb[tb >= as.integer(min_n)])
  K <- length(vg)
  sub_p <- .compute_habitat_text_substrate_p(df, ev)
  if (K < 2L) {
    return(list(
      passes_organismal_gate = FALSE, gate_status = "Unimodal_Single_Regime",
      corroborating_barriers = "None", substrate_label_corroboration_p = sub_p,
      morph_oof_acc = NA_real_, morph_perm_p = NA_real_,
      max_pheno_shift_days = NA_real_, pheno_perm_p = NA_real_,
      has_cytotype_barrier = FALSE, max_gdi = NA_real_
    ))
  }
  ev[!(ev %in% vg)] <- NA_character_
  barriers <- character(0)

  # (a) Blind morphological barrier: spatially blocked OOF CDA > chance + deme-blocked perm p < 0.05
  morph_acc <- NA_real_; morph_p <- NA_real_; pass_morph <- FALSE
  if (exists("run_candidate_lineage_oof_cda", mode = "function") && exists("select_stage06_morph_features", mode = "function")) {
    mcols <- select_stage06_morph_features(df, lineage_vec = ev)
    if (length(mcols) >= 2L) {
      oof_m <- tryCatch(run_candidate_lineage_oof_cda(df, ev, morph_cols = mcols, seed = seed), error = function(e) NULL)
      if (is.list(oof_m) && isTRUE(oof_m$available) && is.finite(oof_m$global_oof_acc)) {
        morph_acc <- as.numeric(oof_m$global_oof_acc)
        chance_thr <- max(0.50, (1.0 / K) + 0.15)
        if (is.data.frame(oof_m$pair_df) && "morph_deme_perm_p" %in% names(oof_m$pair_df)) {
          ps <- suppressWarnings(as.numeric(oof_m$pair_df$morph_deme_perm_p))
          if (any(is.finite(ps))) morph_p <- min(ps[is.finite(ps)])
        }
        if (morph_acc >= chance_thr && is.finite(morph_p) && morph_p < 0.05) {
          pass_morph <- TRUE; barriers <- c(barriers, "Morphology")
        }
      }
    }
  }

  # (b) Blind allochronic phenological barrier: Hopkins circular shift >= 12 days at deme perm p < 0.05
  max_dd <- NA_real_; min_pp <- NA_real_; pass_pheno <- FALSE
  if ("hopkins_adjusted_doy" %in% names(df)) {
    hv <- suppressWarnings(as.numeric(df$hopkins_adjusted_doy))
    av <- if ("is_active_anthesis" %in% names(df)) (!is.na(df$is_active_anthesis) & as.logical(df$is_active_anthesis)) else rep(TRUE, n)
    dm <- if (exists("build_15km_deme_ids_s07", mode = "function")) build_15km_deme_ids_s07(df) else paste0("R_", seq_len(n))
    for (a in seq_len(K - 1L)) for (b in seq.int(a + 1L, K)) {
      ia <- which(!is.na(ev) & ev == vg[a] & av & is.finite(hv))
      ib <- which(!is.na(ev) & ev == vg[b] & av & is.finite(hv))
      if (length(ia) < 4L || length(ib) < 4L) next
      tha <- atan2(mean(sin(2.0 * pi * hv[ia] / 365.25)), mean(cos(2.0 * pi * hv[ia] / 365.25)))
      thb <- atan2(mean(sin(2.0 * pi * hv[ib] / 365.25)), mean(cos(2.0 * pi * hv[ib] / 365.25)))
      dd <- abs(atan2(sin(tha - thb), cos(tha - thb))) * 365.25 / (2.0 * pi)
      pp <- if (exists("deme_blocked_perm_test_2group_r", mode = "function")) {
        deme_blocked_perm_test_2group_r(c(hv[ia], hv[ib]), c(rep(0L, length(ia)), rep(1L, length(ib))), dm[c(ia, ib)], is_circular = TRUE, n_perm = 199L, seed = seed + a * 10L + b)
      } else NA_real_
      if (is.finite(dd) && (!is.finite(max_dd) || dd > max_dd)) max_dd <- dd
      if (is.finite(pp) && (!is.finite(min_pp) || pp < min_pp)) min_pp <- pp
      if (is.finite(dd) && dd >= 12.0 && is.finite(pp) && pp < 0.05) pass_pheno <- TRUE
    }
    if (pass_pheno) barriers <- c(barriers, "Phenology")
  }

  # (c) Blind cytotype ploidy barrier: disjoint voucher ploidy levels
  pass_cyto <- FALSE
  if ("voucher_ploidy_level" %in% names(df)) {
    pv <- suppressWarnings(as.integer(df$voucher_ploidy_level))
    pl_sets <- lapply(vg, function(g) unique(pv[!is.na(ev) & ev == g & is.finite(pv)]))
    for (a in seq_len(K - 1L)) for (b in seq.int(a + 1L, K)) {
      if (length(pl_sets[[a]]) >= 1L && length(pl_sets[[b]]) >= 1L && length(intersect(pl_sets[[a]], pl_sets[[b]])) == 0L) pass_cyto <- TRUE
    }
    if (pass_cyto) barriers <- c(barriers, "Cytotype")
  }

  # (d) Blind genomic coalescent barrier: intraspecific gdi >= 0.20 across >= 2 sequenced groups (never species-level interspecific gdi)
  max_gdi <- NA_real_; pass_geno <- FALSE
  if ("coalescent_gdi" %in% names(df)) {
    focal_sp <- if ("species_standardized" %in% names(df)) { sp <- .s06_ds_nz(df$species_standardized); sp <- sp[nzchar(sp)]; if (length(sp) > 0L) names(sort(table(sp), decreasing = TRUE))[1L] else "" } else ""
    gv_gdi <- if (exists("filter_intraspecific_gdi_vec_r", mode = "function") && nzchar(focal_sp)) filter_intraspecific_gdi_vec_r(df, ev, focal_sp) else suppressWarnings(as.numeric(df$coalescent_gdi))
    n_seq_grps <- 0L
    for (g in vg) {
      gg <- gv_gdi[!is.na(ev) & ev == g & is.finite(gv_gdi)]
      if (length(gg) >= 2L) {
        n_seq_grps <- n_seq_grps + 1L
        mg <- stats::median(gg)
        if (!is.finite(max_gdi) || mg > max_gdi) max_gdi <- mg
      }
    }
    if (n_seq_grps >= 2L && is.finite(max_gdi) && max_gdi >= 0.20) {
      pass_geno <- TRUE; barriers <- c(barriers, "Genomics")
    }
  }

  passed <- pass_morph || pass_pheno || pass_cyto || pass_geno
  list(
    passes_organismal_gate = passed,
    gate_status = if (passed) "Corroborated_Organismal_Lineage" else "Facultative_Edaphic_Breadth_or_Plasticity",
    corroborating_barriers = if (length(barriers) > 0L) paste(barriers, collapse = ";") else "None",
    substrate_label_corroboration_p = sub_p,
    morph_oof_acc = if (is.finite(morph_acc)) round(morph_acc, 4) else NA_real_,
    morph_perm_p = if (is.finite(morph_p)) round(morph_p, 4) else NA_real_,
    max_pheno_shift_days = if (is.finite(max_dd)) round(max_dd, 1) else NA_real_,
    pheno_perm_p = if (is.finite(min_pp)) round(min_pp, 4) else NA_real_,
    has_cytotype_barrier = pass_cyto,
    max_gdi = if (is.finite(max_gdi)) round(max_gdi, 4) else NA_real_
  )
}

apply_stage06_dual_stream_lineage_gate_r <- function(df, lin_res, min_n = 5L, seed = 42L) {
  eco_col <- if ("stream_b_ecotype_regime" %in% names(df) && any(grepl("^Ecotype_", .s06_ds_nz(df$stream_b_ecotype_regime)))) {
    .s06_ds_nz(df$stream_b_ecotype_regime)
  } else if ("ecotype_regime" %in% names(df)) {
    .s06_ds_nz(df$ecotype_regime)
  } else rep("", nrow(df))
  eco_only <- ifelse(grepl("^Ecotype_", eco_col), eco_col, NA_character_)
  n_eco_k <- length(unique(stats::na.omit(eco_only)))
  if (n_eco_k < 2L) {
    return(list(
      lin_res = lin_res,
      gate_res = list(
        passes_organismal_gate = FALSE, gate_status = "Unimodal_Single_Regime",
        corroborating_barriers = "None", substrate_label_corroboration_p = NA_real_,
        stream_b_ecotype_k = max(1L, n_eco_k)
      )
    ))
  }

  # Test Stream B strictly within the contiguous sector when an allopatric disjunct also exists
  sec_v <- if ("biogeographic_sector" %in% names(df)) .s06_ds_nz(df$biogeographic_sector) else rep("", nrow(df))
  cont_m <- !nzchar(sec_v) | (sec_v == "Continuous_Range")
  eco_test <- if (length(unique(stats::na.omit(eco_only[cont_m]))) >= 2L) ifelse(cont_m, eco_only, NA_character_) else eco_only
  gate_res <- evaluate_stream_b_biological_corroboration_r(df, eco_test, min_n = min_n, seed = seed)
  gate_res$stream_b_ecotype_k <- n_eco_k

  if (isTRUE(gate_res$passes_organismal_gate)) {
    message(sprintf("[Stage 06 Dual-Stream Gate] Stream B K=%d CORROBORATED by blind organismal barrier(s): %s (substrate label p=%s).",
                    n_eco_k, gate_res$corroborating_barriers, ifelse(is.finite(gate_res$substrate_label_corroboration_p), sprintf("%.4f", gate_res$substrate_label_corroboration_p), "NA")))
    return(list(lin_res = lin_res, gate_res = gate_res))
  }

  # Stream B lacks organismal corroboration: retain ONLY Stream A biological partitions (disjunctions / cryptic morph / genomics)
  df_no_eco <- df
  df_no_eco$ecotype_regime <- if ("species_standardized" %in% names(df)) as.character(df$species_standardized) else "Single_Species"
  df_no_eco$sensu_stricto_ecotype_regime <- ""
  lin_stream_a <- assign_stage06_candidate_lineages(df_no_eco, min_n = min_n)
  message(sprintf("[Stage 06 Dual-Stream Gate] Stream B K=%d lacks blind organismal corroboration -> %s (retaining G=%d Stream A lineage(s); substrate label p=%s).",
                  n_eco_k, gate_res$gate_status, lin_stream_a$n_lineages,
                  ifelse(is.finite(gate_res$substrate_label_corroboration_p), sprintf("%.4f", gate_res$substrate_label_corroboration_p), "NA")))
  list(lin_res = lin_stream_a, gate_res = gate_res)
}

attach_stage06_dual_stream_columns_r <- function(diag_df, df, gate_res) {
  if (!is.data.frame(diag_df) || nrow(diag_df) == 0L) return(diag_df)
  nr <- nrow(diag_df)
  first_num <- function(cn) { if (!(cn %in% names(df))) return(NA_real_); v <- suppressWarnings(as.numeric(df[[cn]])); v <- v[is.finite(v)]; if (length(v) == 0L) NA_real_ else round(v[1L], 4) }
  first_chr <- function(cn) { if (!(cn %in% names(df))) return(NA_character_); v <- .s06_ds_nz(df[[cn]]); v <- v[nzchar(v)]; if (length(v) == 0L) NA_character_ else v[1L] }
  diag_df$stream_a_nunes_p <- rep(first_num("stream_a_nunes_p"), nr)
  diag_df$stream_b_ecotype_k <- rep(if (!is.null(gate_res$stream_b_ecotype_k)) as.integer(gate_res$stream_b_ecotype_k) else 1L, nr)
  diag_df$stream_b_selected_vars <- rep(first_chr("stream_b_selected_vars"), nr)
  diag_df$stream_b_potts_beta <- rep(first_num("stream_b_potts_beta"), nr)
  diag_df$stream_b_nunes_p <- rep(first_num("stream_b_nunes_p"), nr)
  diag_df$stream_ab_ari <- rep(first_num("stream_ab_ari"), nr)
  diag_df$ecotype_biological_gate_status <- rep(if (!is.null(gate_res$gate_status)) as.character(gate_res$gate_status) else "Unimodal_Single_Regime", nr)
  diag_df$organismal_corroborating_barriers <- rep(if (!is.null(gate_res$corroborating_barriers)) as.character(gate_res$corroborating_barriers) else "None", nr)
  diag_df$substrate_label_corroboration_p <- rep(if (!is.null(gate_res$substrate_label_corroboration_p) && is.finite(gate_res$substrate_label_corroboration_p)) round(as.numeric(gate_res$substrate_label_corroboration_p), 4) else NA_real_, nr)
  diag_df
}
