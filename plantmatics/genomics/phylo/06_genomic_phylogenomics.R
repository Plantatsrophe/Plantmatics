#!/usr/bin/env Rscript
# ==============================================================================
# Script: plantmatics/genomics/phylo/06_genomic_phylogenomics.R
# Project: Plantmatics | Affiliation: UNC-Chapel Hill Herbarium (NCU)
# Standalone Step 06 Nuclear & Organellar Phylogenomics Stream: allele-sharing
# distances, M/P concordance, PCoA, PAM, fold-internal LORO-CV shrinkage DAPC
# (Thia 2023 K-1 cap + OOF temperature + orthogonal-subspace OSR), (h, Q12)
# AIC posterior hybrid weights, f-branch, Solis-Lemus & Ane quartets, reciprocal
# gdi, SQLite persistence (`20261127`), post-hoc MLPE/MSR/Mantel, & 300-DPI PNG.
# ==============================================================================

suppressPackageStartupMessages({
  for (.pkg in c("ape", "cluster", "ggplot2", "ggrepel", "patchwork", "dplyr", "readr", "optparse")) {
    if (requireNamespace(.pkg, quietly = TRUE)) library(.pkg, character.only = TRUE)
  }
})
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)

.src_step06_rel <- function(rel_path) {
  if (exists("plantmatics_source_once", mode = "function")) return(plantmatics_source_once(rel_path, optional = TRUE))
  dirs <- unique(dirname(c(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), as.character(unlist(lapply(sys.frames(), function(fr) fr$ofile))))))
  dirs <- dirs[!is.na(dirs) & nzchar(dirs)]
  cands <- unique(c(rel_path, if (length(dirs) > 0L) c(file.path(dirs, basename(rel_path)), file.path(dirs, "..", "..", rel_path)) else character(0)))
  for (p in cands) if (!is.na(p) && nzchar(p) && file.exists(p)) { source(p); return(invisible(TRUE)) }
  invisible(FALSE)
}

if (!exists("persist_step06_genomics_to_sqlite", mode = "function")) .src_step06_rel("plantmatics/core/r_bridge/db_utils.R")
if (!exists("save_packera_png_300", mode = "function")) .src_step06_rel("plantmatics/figures/shared/theme_plantmatics_pub.R")
if (!exists(".compute_allele_sharing_distance", mode = "function")) .src_step06_rel("plantmatics/genomics/phylo/step06_phylogenomics_utils.R")
if (!exists("compute_microhaplotype_coancestry", mode = "function")) .src_step06_rel("plantmatics/genomics/coalescent/step06_reticulation_coancestry.R")
if (!exists("thin_dosage_one_snp_per_contig", mode = "function")) .src_step06_rel("plantmatics/genomics/phylo/step06_ld_and_triangulaR_utils.R")
if (!exists("run_step06_landscape_genomics", mode = "function")) .src_step06_rel("plantmatics/genomics/phylo/step06_spatial_landscape_genomics.R")
if (!exists("load_public_packera_backbone", mode = "function")) .src_step06_rel("plantmatics/genomics/phylo/step06_public_backbone.R")
if (!exists("select_admixture_k_cross_entropy", mode = "function")) .src_step06_rel("plantmatics/genomics/phylo/step06_model_selection.R")
if (!exists("render_fig06a_genomic_pcoa_tree_png", mode = "function")) .src_step06_rel("plantmatics/figures/eco_geno_plates/step06_figures.R")
if (!exists("render_fig06c_cytonuclear_paralog_cytotype_png", mode = "function")) .src_step06_rel("plantmatics/figures/eco_geno_plates/step06c_figures.R")
.S06_ORIG_FA <- if (exists("render_fig06a_genomic_pcoa_tree_png", mode = "function")) render_fig06a_genomic_pcoa_tree_png else NULL
.S06_ORIG_FB <- if (exists("render_fig06b_reticulation_gdi_png", mode = "function")) render_fig06b_reticulation_gdi_png else NULL
.S06_ORIG_FC <- if (exists("render_fig06c_cytonuclear_paralog_cytotype_png", mode = "function")) render_fig06c_cytonuclear_paralog_cytotype_png else NULL
if (!exists("run_step06_dynamic_public_tier", mode = "function")) .src_step06_rel("plantmatics/genomics/phylo/step06_dynamic_tier_engine.R")
if (!exists("render_step06_tier_plates_png", mode = "function")) .src_step06_rel("plantmatics/figures/eco_geno_plates/step06_tier_figures.R")
if (!exists("compute_step06_phylo_cache_key_r", mode = "function")) .src_step06_rel("plantmatics/genomics/phylo/step06_phylo_cache_utils.R")
if (!exists("gate_admixture_k_against_spatial_ibd_r", mode = "function")) .src_step06_rel("plantmatics/genomics/phylo/step06_dual_stream_utils.R")
if (!exists("evaluate_uniform_diploid_sensitivity_r", mode = "function")) .src_step06_rel("plantmatics/genomics/phylo/step06_sensitivity_and_regen_utils.R")
if (!exists("dispatch_step06_evolutionary_mode_r", mode = "function")) .src_step06_rel("plantmatics/genomics/coalescent/step06_evolutionary_modes.R")
if (!exists("run_step06_selective_pipeline_r", mode = "function")) .src_step06_rel("plantmatics/genomics/phylo/step06_selective_dispatch.R")

.resolve_step06_db_env <- function(default = "") {
  for (k in c("PLANTMATICS_DB_PATH")) {
    v <- Sys.getenv(k, unset = "")
    if (nzchar(trimws(v))) return(trimws(v))
  }
  default
}

parse_step06_args <- function(cli_args = commandArgs(trailingOnly = TRUE)) {
  parser <- optparse::OptionParser()
  parser <- optparse::add_option(parser, c("--genomics-dir"), type = "character", default = "data/genomics")
  parser <- optparse::add_option(parser, c("--raw-genomics-dir"), type = "character", default = "")
  parser <- optparse::add_option(parser, c("--parsed-dir"), type = "character", default = "")
  parser <- optparse::add_option(parser, c("--genomic-dir"), type = "character", default = "")
  parser <- optparse::add_option(parser, c("--out-dir"), type = "character", default = "outputs/genomics")
  parser <- optparse::add_option(parser, c("--tables-dir"), type = "character", default = "")
  parser <- optparse::add_option(parser, c("--output-tables"), type = "character", default = "outputs/tables")
  parser <- optparse::add_option(parser, c("--output-figures"), type = "character", default = "outputs/figures")
  parser <- optparse::add_option(parser, c("--figure-a"), type = "character", default = "")
  parser <- optparse::add_option(parser, c("--figure-b"), type = "character", default = "")
  parser <- optparse::add_option(parser, c("--figure-c"), type = "character", default = "")
  parser <- optparse::add_option(parser, c("--vouchers"), type = "character", default = "")
  parser <- optparse::add_option(parser, c("--focal-taxon"), type = "character", default = "")
  parser <- optparse::add_option(parser, c("--intraspecific-mode"), action = "store_true", default = FALSE)
  parser <- optparse::add_option(parser, c("--genomic-tier"), type = "character", default = "legacy")
  parser <- optparse::add_option(parser, c("--genomics-plan"), type = "character", default = Sys.getenv("PLANTMATICS_GENOMICS_PLAN", unset = ""))
  parser <- optparse::add_option(parser, c("--evolutionary-mode"), type = "character", default = Sys.getenv("PLANTMATICS_EVOLUTIONARY_MODE", unset = "auto"))
  parser <- optparse::add_option(parser, c("--run-id"), type = "character", default = Sys.getenv("RUN_ID", unset = "canonical"))
  parser <- optparse::add_option(parser, c("--db"), type = "character", default = "")
  parser <- optparse::add_option(parser, c("--db-path"), type = "character", default = .resolve_step06_db_env(""))
  parser <- optparse::add_option(parser, c("--demo"), action = "store_true", default = FALSE)
  optparse::parse_args(parser, args = cli_args)
}

.resolve_first_nonempty <- function(...) {
  for (v in list(...)) if (!is.null(v) && nzchar(trimws(as.character(v)))) return(trimws(as.character(v)))
  ""
}

run_step06_genomic_phylogenomics <- function(opts) {
  raw_geno_dir <- .resolve_first_nonempty(opts[["raw-genomics-dir"]], opts[["genomics-dir"]], "data/genomics")
  parsed_dir <- .resolve_first_nonempty(opts[["parsed-dir"]], opts[["genomic-dir"]], "outputs/reports")
  out_dir <- .resolve_first_nonempty(opts[["out-dir"]], "outputs/genomics")
  tables_dir <- .resolve_first_nonempty(opts[["tables-dir"]], opts[["output-tables"]], "")
  fig_dir <- .resolve_first_nonempty(opts[["output-figures"]], "outputs/figures")
  eff_db_in <- .resolve_first_nonempty(opts[["db"]], opts[["db-path"]], "")

  samples_csv <- file.path(parsed_dir, "parsed_genomic_samples.csv")
  dosage_tsv <- file.path(parsed_dir, "allele_dosage_matrix.tsv")
  manifest_json <- file.path(parsed_dir, "genomic_manifest.json")
  tier_manifest_json <- file.path(parsed_dir, "genomic_tier_manifest.json")
  eff_db_ro <- if (nzchar(eff_db_in)) eff_db_in else .resolve_step06_db_env("data/plantmatics.sqlite")
  plan_json <- .resolve_first_nonempty(opts[["genomics-plan"]], Sys.getenv("PLANTMATICS_GENOMICS_PLAN", unset = ""))
  if (nzchar(plan_json) && file.exists(plan_json) && exists("run_step06_selective_pipeline_r", mode = "function")) return(run_step06_selective_pipeline_r(plan_json, opts, parsed_dir, out_dir, tables_dir, fig_dir, eff_db_in))
  if (file.exists(tier_manifest_json) && requireNamespace("jsonlite", quietly = TRUE)) {
    tm <- tryCatch(jsonlite::fromJSON(tier_manifest_json, simplifyVector = TRUE), error = function(e) NULL)
    if (!is.null(tm) && !is.null(tm$active_genomic_tier) && tm$active_genomic_tier %in% c("Tier_2_Public_HybSeq", "Tier_3_Public_MultiLocus", "Tier_4_Cytology_Gap")) {
      return(run_step06_dynamic_public_tier(tm, opts, raw_geno_dir, parsed_dir, out_dir, tables_dir, fig_dir, eff_db_ro))
    }
  }
  if (!file.exists(samples_csv) || !file.exists(dosage_tsv)) {
    message("[Step 06/07] No genomic files staged in ", parsed_dir, " - skipping standalone Step 06")
    return(invisible(NULL))
  }

  samples_df <- utils::read.csv(samples_csv, stringsAsFactors = FALSE)
  pass_df <- samples_df[!is.na(samples_df$geno_quality_pass) & as.integer(samples_df$geno_quality_pass) == 1L, , drop = FALSE]
  if (nrow(pass_df) < 3L) {
    message("[Step 06/07] Fewer than 3 QC-passing genomic samples - skipping standalone Step 06")
    return(invisible(NULL))
  }
  skip_f6_early <- if (exists("is_packera_skip_figures", mode = "function")) is_packera_skip_figures() else identical(trimws(Sys.getenv("PLANTMATICS_SKIP_FIGURES", unset = Sys.getenv("PLANTMATICS_SKIP_FIGURES", unset = ""))), "1")
  v_df_s6_pre <- if (!is.null(opts$vouchers) && nzchar(opts$vouchers) && file.exists(opts$vouchers)) tryCatch(utils::read.csv(opts$vouchers, stringsAsFactors = FALSE), error = function(e) data.frame()) else data.frame()
  run_v_taxa_pre <- if (nrow(v_df_s6_pre) > 0L && "species_standardized" %in% names(v_df_s6_pre)) unique(trimws(as.character(v_df_s6_pre$species_standardized[!is.na(v_df_s6_pre$species_standardized) & nzchar(trimws(as.character(v_df_s6_pre$species_standardized)))]))) else character(0)
  s06_ckey <- if (!isTRUE(opts$demo) && exists("compute_step06_phylo_cache_key_r", mode = "function")) compute_step06_phylo_cache_key_r(pass_df, dosage_tsv = dosage_tsv, parsed_dir = parsed_dir, raw_geno_dir = raw_geno_dir, active_tier = "Tier_1_NextRAD_PopGen", focal_taxon = opts[["focal-taxon"]], intraspecific_mode = isTRUE(opts[["intraspecific-mode"]]), extra_taxa = run_v_taxa_pre, boot_cap = Sys.getenv("PLANTMATICS_COALESCENT_BOOT_CAP", unset = "")) else NULL
  if (isTRUE(skip_f6_early) && !is.null(s06_ckey) && exists("try_restore_step06_phylo_cache_r", mode = "function")) {
    c_hit <- try_restore_step06_phylo_cache_r(s06_ckey, out_dir = out_dir, tables_dir = tables_dir, raw_geno_dir = raw_geno_dir, run_id = opts[["run-id"]], db_path = eff_db_in, vouchers_csv = opts$vouchers, focal_taxon = trimws(as.character(opts[["focal-taxon"]])), run_v_taxa = run_v_taxa_pre, demo = isTRUE(opts$demo), parsed_dir = parsed_dir)
    if (!is.null(c_hit) && isTRUE(c_hit$hit)) return(invisible(c_hit$assign_df))
  }

  dos_df <- if (requireNamespace("data.table", quietly = TRUE)) as.data.frame(data.table::fread(dosage_tsv, sep = "\t", data.table = FALSE, showProgress = FALSE)) else readr::read_tsv(dosage_tsv, show_col_types = FALSE, progress = FALSE)
  dos_df$genetic_sample_id <- as.character(dos_df$genetic_sample_id)
  common_ids <- intersect(pass_df$genetic_sample_id, dos_df$genetic_sample_id)
  pass_df <- pass_df[match(common_ids, pass_df$genetic_sample_id), , drop = FALSE]
  dos_mat <- as.matrix(dos_df[match(common_ids, dos_df$genetic_sample_id), setdiff(names(dos_df), "genetic_sample_id"), drop = FALSE])
  storage.mode(dos_mat) <- "numeric"; rownames(dos_mat) <- common_ids
  locus_w <- .load_locus_weights_tsv(parsed_dir, colnames(dos_mat))
  if (exists("thin_dosage_one_snp_per_contig", mode = "function")) {
    ld_res <- thin_dosage_one_snp_per_contig(dos_mat, locus_weights = locus_w)
    if (ld_res$n_thinned < ld_res$n_raw) message(sprintf("[Step 06 LD] 1-SNP/contig thinning retained %d/%d loci.", ld_res$n_thinned, ld_res$n_raw))
    dos_mat <- ld_res$dos_mat; locus_w <- ld_res$locus_weights
  }

  is_out_row <- (if ("role_in_run" %in% names(pass_df)) (!is.na(pass_df$role_in_run) & tolower(as.character(pass_df$role_in_run)) == "outgroup") else rep(FALSE, nrow(pass_df))) |
    (if ("species_standardized" %in% names(pass_df)) (!is.na(pass_df$species_standardized) & grepl("^Erechtites", as.character(pass_df$species_standardized), ignore.case = TRUE)) else rep(FALSE, nrow(pass_df)))
  is_intra_pol <- isTRUE(opts[["intraspecific-mode"]]) && ("role_in_run" %in% names(pass_df)) && any(pass_df$role_in_run == "polarizing_sister", na.rm = TRUE)
  excl_ord <- is_out_row | (if (is_intra_pol) (!is.na(pass_df$role_in_run) & pass_df$role_in_run == "polarizing_sister") else rep(FALSE, nrow(pass_df)))
  ord_idx <- which(!excl_ord)
  if (length(ord_idx) < 3L) ord_idx <- seq_len(nrow(pass_df))
  dos_ord <- dos_mat[ord_idx, , drop = FALSE]; pass_ord <- pass_df[ord_idx, , drop = FALSE]

  dist_res <- .compute_allele_sharing_distance(dos_mat, locus_weights = locus_w); d_mat <- dist_res$dist; d_raw <- dist_res$raw_dist
  d_ord <- d_mat[ord_idx, ord_idx, drop = FALSE]
  rep_conc <- rep(NA_real_, nrow(pass_df)); rep_ids <- as.character(pass_df$replicate_pair_id)
  for (i in seq_len(nrow(pass_df))) {
    if (!is.na(rep_ids[i]) && nzchar(rep_ids[i])) {
      mates <- setdiff(which(rep_ids == rep_ids[i]), i)
      if (length(mates) > 0L && any(is.finite(d_raw[i, mates]))) rep_conc[i] <- max(0.0, min(1.0, 1.0 - mean(d_raw[i, mates], na.rm = TRUE)))
    }
  }

  pco_fit <- stats::cmdscale(stats::as.dist(d_ord), k = min(8L, max(1L, nrow(pass_ord) - 1L)), eig = TRUE)
  eig_pos <- pmax(0.0, pco_fit$eig)
  eig_pct <- if (sum(eig_pos) > 0) 100.0 * eig_pos / sum(eig_pos) else rep(100.0 / max(1L, length(eig_pos)), max(2L, length(eig_pos)))
  pts_mat <- if (is.matrix(pco_fit$points)) pco_fit$points else matrix(0.0, nrow = nrow(pass_ord), ncol = 0L)
  k_use <- max(2L, min(6L, max(2L, ncol(pts_mat)), max(2L, sum(eig_pos > 1e-9))))
  pco_coords <- matrix(0.0, nrow = nrow(pass_df), ncol = k_use, dimnames = list(common_ids, paste0("PCo", seq_len(k_use))))
  nc_copy <- min(k_use, ncol(pts_mat))
  if (nc_copy > 0L) pco_coords[ord_idx, seq_len(nc_copy)] <- pts_mat[, seq_len(nc_copy), drop = FALSE]
  pass_df$PCo1 <- pco_coords[, 1L]; pass_df$PCo2 <- pco_coords[, 2L]

  ce_res <- select_admixture_k_cross_entropy(dos_ord, d_mat = d_ord, k_max = min(8L, max(1L, nrow(dos_ord) - 1L)), n_folds = 5L, seed = 202611L, locus_weights = locus_w)
  best_k <- as.integer(ce_res$best_k)
  sel_ce_row <- ce_res$table_df[ce_res$table_df$K == best_k, , drop = FALSE]
  best_sil <- if (nrow(sel_ce_row) > 0L && is.finite(sel_ce_row$pam_silhouette[1L])) as.numeric(sel_ce_row$pam_silhouette[1L]) else NA_real_
  clus_ord <- rep(1L, nrow(pass_ord)); geno_ibd_p <- NA_real_
  if (best_k >= 2L && nrow(pass_ord) > best_k) {
    pam_fit <- if (requireNamespace("cluster", quietly = TRUE)) tryCatch(cluster::pam(stats::as.dist(d_ord), k = best_k, diss = TRUE), error = function(e) NULL) else NULL
    clus_ord <- if (!is.null(pam_fit)) pam_fit$clustering else max.col(ce_res$Q_opt, ties.method = "first")
  }
  if (isTRUE(opts[["intraspecific-mode"]]) && best_k >= 2L && exists("gate_admixture_k_against_spatial_ibd_r", mode = "function")) {
    ibd_gate <- gate_admixture_k_against_spatial_ibd_r(pass_ord, d_ord, clus_ord, ce_res$Q_opt, best_k, db_path = eff_db_ro)
    geno_ibd_p <- ibd_gate$msr_ibd_p
    if (isTRUE(ibd_gate$collapsed_to_k1)) {
      message(sprintf("[Step 06 Stream B IBD Gate] Collapsed K=%d -> K=1 (%s | delta_AICc=%.2f, MSR p=%.4f).", best_k, ibd_gate$status, ifelse(is.finite(ibd_gate$delta_aicc), ibd_gate$delta_aicc, NA_real_), ifelse(is.finite(geno_ibd_p), geno_ibd_p, NA_real_)))
      best_k <- ibd_gate$best_k; clus_ord <- ibd_gate$clus_ord; ce_res$Q_opt <- ibd_gate$q_mat_ord; best_sil <- NA_real_
    }
  }
  gen_cluster <- ifelse(is_out_row, "Outgroup", "Polarizing_Sister")
  gen_cluster[ord_idx] <- sprintf("Geno_Cluster_%d", as.integer(clus_ord))

  is_holdout <- .is_step06_concept_or_heterotypic_holdout(pass_df)
  is_ref_anchor <- (is.na(pass_df$is_putative_novel_or_hybrid_query) | as.integer(pass_df$is_putative_novel_or_hybrid_query) == 0L) &
    !is_holdout & !excl_ord & !is.na(pass_df$species_standardized) & nzchar(pass_df$species_standardized)
  ref_idx <- which(is_ref_anchor); ref_tbl <- table(pass_df$species_standardized[ref_idx]); keep_taxa <- names(ref_tbl[ref_tbl >= 1L])
  if (length(keep_taxa) >= 2L) ref_idx <- ref_idx[pass_df$species_standardized[ref_idx] %in% keep_taxa] else keep_taxa <- names(ref_tbl)

  y_ref <- pass_df$species_standardized[ref_idx]
  K_ref <- length(unique(y_ref[!is.na(y_ref) & nzchar(y_ref)]))
  m_dapc <- min(max(1L, K_ref - 1L), 5L, ncol(pco_coords), max(1L, length(ref_idx) - K_ref))
  non_ref_idx <- setdiff(seq_len(nrow(pass_df)), ref_idx)
  if (length(ref_idx) >= 3L) {
    p_req <- min(max(m_dapc + 4L, 8L), max(1L, length(ref_idx) - 1L))
    oos_full <- .project_pcoa_gower_oos(d_mat[ref_idx, ref_idx, drop = FALSE], d_mat[non_ref_idx, ref_idx, drop = FALSE], k_max = p_req)
    k_f <- ncol(oos_full$X_train)
    X_full <- matrix(0.0, nrow = nrow(pass_df), ncol = k_f, dimnames = list(common_ids, paste0("PCo", seq_len(k_f))))
    X_full[ref_idx, ] <- oos_full$X_train
    if (length(non_ref_idx) > 0L) X_full[non_ref_idx, ] <- oos_full$X_test
    X_dapc <- X_full[, seq_len(min(m_dapc, k_f)), drop = FALSE]
  } else {
    X_full <- pco_coords
    X_dapc <- X_full[, seq_len(min(ncol(X_full), max(1L, m_dapc))), drop = FALSE]
  }
  oof_pred <- rep(NA_character_, length(ref_idx)); oof_logloss <- rep(NA_real_, length(ref_idx))
  is_single_sp_intra <- isTRUE(opts[["intraspecific-mode"]]) && (K_ref < 2L)
  y_loro <- if (is_single_sp_intra && best_k >= 2L) gen_cluster[ref_idx] else y_ref
  eval_loro_ri <- function(ri) {
    i_global <- ref_idx[ri]; rep_i <- rep_ids[i_global]
    hold_mask <- if (!is.na(rep_i) && nzchar(rep_i)) (rep_ids[ref_idx] == rep_i) else (seq_along(ref_idx) == ri)
    tr_sub <- which(!hold_mask); tr_idx <- match(ref_idx[tr_sub], ord_idx); te_idx <- match(i_global, ord_idx)
    if (length(tr_sub) < 3L || any(is.na(tr_idx)) || is.na(te_idx)) return(NULL)
    y_tr_fold <- if (is_single_sp_intra && best_k >= 2L) .refit_fold_pam_labels_r(d_ord[tr_idx, tr_idx, drop = FALSE], y_loro[tr_sub], best_k) else y_loro[tr_sub]
    k_tr_cls <- length(unique(y_tr_fold[!is.na(y_tr_fold) & nzchar(y_tr_fold)]))
    if (k_tr_cls < 2L || sum(y_tr_fold == y_loro[ri], na.rm = TRUE) < 1L) return(NULL)
    k_fold <- min(max(1L, k_tr_cls - 1L), 5L, max(1L, length(tr_idx) - k_tr_cls), max(1L, length(tr_idx) - 1L))
    oos_cv <- .project_pcoa_gower_oos(d_ord[tr_idx, tr_idx, drop = FALSE], d_ord[te_idx, tr_idx, drop = FALSE], k_max = k_fold)
    if (ncol(oos_cv$X_train) < 1L) return(NULL)
    cv_fit <- .fit_shrinkage_dapc(oos_cv$X_train, y_tr_fold, oos_cv$X_test, temperature = 1.0)
    list(ri = ri, ig = i_global, pred = cv_fit$pred[1L], raw_logits = cv_fit$raw_logits[1L, ])
  }
  nw_lr <- if (length(ref_idx) >= 8L && exists("plantmatics_par_lapply", mode = "function") && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(64L, length(ref_idx)) else 1L
  loro_res <- if (nw_lr > 1L) plantmatics_par_lapply(seq_along(ref_idx), eval_loro_ri, mc.cores = nw_lr) else lapply(seq_along(ref_idx), eval_loro_ri)
  oof_logits <- vector("list", length(ref_idx))
  for (lr in loro_res) if (!is.null(lr)) { oof_pred[lr$ri] <- lr$pred; oof_logits[[lr$ri]] <- lr$raw_logits }
  oof_temp <- .calibrate_oof_temperature_r(oof_logits, y_loro, t_bounds = c(0.5, 5.0))
  full_model <- .fit_shrinkage_dapc(X_dapc[ref_idx, , drop = FALSE], y_ref, X_dapc, temperature = oof_temp)
  pred_taxon <- full_model$pred; post_prob <- full_model$max_p; margin_vec <- full_model$margin; probs_mat <- full_model$probs
  for (lr in loro_res) {
    if (is.null(lr)) next
    rep_i <- rep_ids[lr$ig]
    h_m <- if (!is.na(rep_i) && nzchar(rep_i)) (rep_ids[ref_idx] == rep_i) else (seq_along(ref_idx) == lr$ri)
    oth <- which(!h_m & !vapply(oof_logits, is.null, logical(1L)))
    t_i <- if (length(oth) >= 3L) .calibrate_oof_temperature_r(oof_logits[oth], y_loro[oth], t_bounds = c(0.5, 5.0)) else oof_temp
    p_row <- .softmax_temp_rows_r(matrix(lr$raw_logits, nrow = 1L, dimnames = list(NULL, names(lr$raw_logits))), t_i)
    p_v <- p_row[1L, ]; p_true <- if (as.character(y_loro[lr$ri]) %in% names(p_v)) as.numeric(p_v[[as.character(y_loro[lr$ri])]]) else 1e-6
    oof_logloss[lr$ri] <- -log(min(1.0 - 1e-6, max(1e-6, p_true)))
    if (!is_single_sp_intra) {
      mx_p <- max(p_v); sc_p <- sort(p_v, decreasing = TRUE)[min(2L, length(p_v))]
      pred_taxon[lr$ig] <- lr$pred; post_prob[lr$ig] <- mx_p; margin_vec[lr$ig] <- if (length(p_v) >= 2L) (mx_p - sc_p) else mx_p
      probs_mat[lr$ig, ] <- 0.0; common_cols <- intersect(colnames(probs_mat), names(p_v))
      if (length(common_cols) > 0L) probs_mat[lr$ig, common_cols] <- p_v[common_cols]
    }
  }
  if (is_intra_pol) {
    pol_i <- which(pass_df$role_in_run == "polarizing_sister")
    pred_taxon[pol_i] <- pass_df$species_standardized[pol_i]; post_prob[pol_i] <- 1.0; margin_vec[pol_i] <- 1.0
  }
  valid_oof <- !is.na(oof_pred)
  if (exists("format_loro_eval_audit_r", mode = "function")) message(format_loro_eval_audit_r(y_loro, oof_pred)$summary_msg)
  loro_acc <- if (any(valid_oof)) mean(oof_pred[valid_oof] == y_loro[valid_oof], na.rm = TRUE) else NA_real_
  loro_kappa <- if (sum(valid_oof) >= 2L) .compute_kappa_r(y_loro[valid_oof], oof_pred[valid_oof]) else NA_real_
  loro_logloss <- if (any(is.finite(oof_logloss))) mean(oof_logloss, na.rm = TRUE) else NA_real_

  tree_files <- character(0); q_files <- character(0)
  if (file.exists(manifest_json)) {
    m_txt <- gsub("[\r\n]+", " ", paste(readLines(manifest_json, warn = FALSE), collapse = " "))
    ext_paths <- function(key) {
      m <- regexec(sprintf('"%s"[[:space:]]*:[[:space:]]*\\[([^]]*)\\]', key), m_txt); hit <- regmatches(m_txt, m)[[1L]]
      if (length(hit) < 2L) character(0) else gsub('^"|"$', "", regmatches(hit[2L], gregexpr('"([^"]+)"', hit[2L]))[[1L]])
    }
    tree_files <- ext_paths("tree_files"); q_files <- ext_paths("admixture_q_files")
  }
  if (length(tree_files) > 0L) tree_files <- tree_files[!grepl("^public_packera_", basename(as.character(tree_files)), ignore.case = TRUE)]
  if (length(tree_files) == 0L && dir.exists(raw_geno_dir)) {
    cand_tf <- sort(list.files(raw_geno_dir, full.names = TRUE, recursive = TRUE)); b_tf <- basename(cand_tf)
    tree_files <- cand_tf[grepl("^RAxML_bestTree|\\.(treefile|tre|nwk|tree)$", b_tf, ignore.case = TRUE) & !grepl("^public_packera_", b_tf, ignore.case = TRUE)]
  }

  q_ext <- .read_admixture_q_if_present(q_files, common_ids, keep_taxa, probs_mat)
  q_mat_ord <- if (!is.null(q_ext)) q_ext[ord_idx, , drop = FALSE] else ce_res$Q_opt
  q_mat <- matrix(0.0, nrow = nrow(pass_df), ncol = ncol(q_mat_ord), dimnames = list(common_ids, colnames(q_mat_ord)))
  q_mat[ord_idx, ] <- q_mat_ord
  if (any(!seq_len(nrow(pass_df)) %in% ord_idx)) q_mat[-ord_idx, 1L] <- 1.0
  if (ncol(q_mat) >= 2L && length(ref_idx) >= 2L && length(keep_taxa) >= 2L && (is.null(colnames(q_mat)) || !all(colnames(q_mat) %in% keep_taxa))) {
    if (is.null(colnames(q_mat))) colnames(q_mat) <- paste0("Ancestry_K", seq_len(ncol(q_mat)))
    M_work <- matrix(0.0, nrow = length(keep_taxa), ncol = ncol(q_mat), dimnames = list(keep_taxa, colnames(q_mat)))
    for (ti in seq_along(keep_taxa)) {
      t_rows <- ref_idx[y_ref == keep_taxa[ti]]
      if (length(t_rows) > 0L) M_work[ti, ] <- colMeans(q_mat[t_rows, , drop = FALSE], na.rm = TRUE)
    }
    M_work[!is.finite(M_work)] <- -1.0
    for (step_m in seq_len(min(nrow(M_work), ncol(M_work)))) {
      mx_v <- max(M_work); if (!is.finite(mx_v) || mx_v < 0.50) break
      rc <- which(M_work == mx_v, arr.ind = TRUE)[1L, ]
      colnames(q_mat)[rc[2L]] <- keep_taxa[rc[1L]]; M_work[rc[1L], ] <- -1.0; M_work[, rc[2L]] <- -1.0
    }
  }
  q_cols <- colnames(q_mat); q_max <- apply(q_mat, 1L, max)
  is_admixed <- integer(nrow(pass_df)); p1 <- character(nrow(pass_df)); p2 <- character(nrow(pass_df)); q_json <- character(nrow(pass_df))
  for (i in seq_len(nrow(pass_df))) {
    wi <- q_mat[i, ]; ord_w <- order(wi, decreasing = TRUE); nz <- which(wi >= 0.02)
    q_json[i] <- paste0("{", paste(vapply(nz[order(wi[nz], decreasing = TRUE)], function(j) .json_escape_kv(q_cols[j], wi[j]), character(1)), collapse = ", "), "}")
    p1[i] <- q_cols[ord_w[1L]]; p2[i] <- if (length(ord_w) >= 2L && wi[ord_w[2L]] >= 0.15) q_cols[ord_w[2L]] else NA_character_
    is_admixed[i] <- if (q_max[i] < 0.80 && !is.na(p2[i])) 1L else 0L
  }
  if (length(unique(y_ref[!is.na(y_ref) & nzchar(y_ref)])) < 2L) {
    margin_vec <- ifelse(is_admixed == 0L & is.finite(q_max), pmax(margin_vec, pmax(0.0, 2.0 * q_max - 1.0)), margin_vec)
  }
  phylo_res <- .extract_phylo_metrics(tree_files, pass_df)

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  if (file.exists(tier_manifest_json)) file.copy(tier_manifest_json, file.path(out_dir, "genomic_tier_manifest.json"), overwrite = TRUE)
  phylo_res$clade_summary <- evaluate_ml_tree_model_and_support(raw_geno_dir, phylo_res$tree, pass_df, out_dir)
  pub_bb <- load_public_packera_backbone(raw_geno_dir)
  coanc_res <- compute_microhaplotype_coancestry(pass_ord$genetic_sample_id, dos_ord, raw_geno_dir)
  coanc_full_cl <- rep("Polarizing_Sister", nrow(pass_df)); coanc_full_cl[ord_idx] <- coanc_res$cluster
  tri_res <- compute_hybrid_index_q12(pass_df, dos_mat, q_mat, p1, p2, d_mat, locus_weights = locus_w)
  fb_res <- compute_tree_guided_fbranch(pass_df, dos_mat, raw_geno_dir, backbone = pub_bb, all_samples_df = samples_df)
  cf_res <- compute_quartet_concordance_snps2cf(pass_df, dos_mat, locus_weights = locus_w)
  v_df_s6 <- v_df_s6_pre; run_v_taxa <- run_v_taxa_pre
  pub_eval <- evaluate_public_backbone_and_organellar(pass_df, raw_geno_dir, out_dir, extra_taxa = run_v_taxa, parsed_dir = parsed_dir)
  is_admixed[tri_res$hybrid_class == "Divergent_NonHybrid_Lineage"] <- 0L

  # Open-set genomic rejection gate (Malinsky et al. 2018 fineRADstructure exclusivity + Leys et al. 2013 MAD distance)
  is_novel_q <- if ("is_putative_novel_or_hybrid_query" %in% names(pass_df)) (!is.na(pass_df$is_putative_novel_or_hybrid_query) & as.integer(pass_df$is_putative_novel_or_hybrid_query) == 1L) else rep(FALSE, nrow(pass_df))
  is_pol_row <- if (is_intra_pol && ("role_in_run" %in% names(pass_df))) (!is.na(pass_df$role_in_run) & (pass_df$role_in_run == "polarizing_sister")) else rep(FALSE, nrow(pass_df))
  coanc_ref_clusters <- unique(coanc_full_cl[ref_idx][!is.na(coanc_full_cl[ref_idx]) & nzchar(coanc_full_cl[ref_idx])])
  geno_coanc_excl <- as.integer(
    !(seq_len(nrow(pass_df)) %in% ref_idx) & !is_pol_row &
      !is.na(coanc_full_cl) & nzchar(coanc_full_cl) &
      (length(coanc_ref_clusters) >= 1L) & !(coanc_full_cl %in% coanc_ref_clusters)
  )
  geno_near_ref_d <- vapply(seq_len(nrow(pass_df)), function(i) {
    mates <- setdiff(ref_idx, i); if (length(mates) == 0L) return(NA_real_)
    vv <- d_mat[i, mates]; vv <- vv[is.finite(vv)]; if (length(vv) == 0L) NA_real_ else min(vv)
  }, numeric(1L))
  ref_nn_cut <- Inf
  if (length(ref_idx) >= 3L) {
    rn_fin <- geno_near_ref_d[ref_idx]; rn_fin <- rn_fin[is.finite(rn_fin)]
    if (length(rn_fin) >= 2L) ref_nn_cut <- stats::median(rn_fin) + 2.5 * max(0.02, stats::mad(rn_fin))
  }
  osr_sub <- .compute_open_set_mahal_subspace_r(X_full, ref_idx, m_dapc, full_model)
  geno_open_rej <- as.integer(
    (is_novel_q | is_holdout) & !is_pol_row & (is_admixed == 0L) & (
      (geno_coanc_excl == 1L) | (!is.na(tri_res$hybrid_class) & tri_res$hybrid_class == "Divergent_NonHybrid_Lineage") |
      (is.finite(geno_near_ref_d) & is.finite(ref_nn_cut) & (geno_near_ref_d > ref_nn_cut)) |
      (is.finite(osr_sub$d2_comb) & is.finite(osr_sub$d2_cut) & (osr_sub$d2_comb > osr_sub$d2_cut))
    )
  )
  open_rej_nov <- is_novel_q & (geno_open_rej == 1L)
  if (any(open_rej_nov)) { pred_taxon[open_rej_nov] <- "Open_Set_Novel_Lineage"; post_prob[open_rej_nov] <- NA_real_; margin_vec[open_rej_nov] <- NA_real_ }

  coal_res <- run_step06_dual_stream_coalescent_r(pass_df, dos_mat, gen_cluster, samples_csv, dosage_tsv, raw_geno_dir, out_dir, opts, db_path = eff_db_ro)
  gdi_df <- coal_res$gdi_df; gdi_s_df <- coal_res$gdi_s_df
  gdi_vec <- coal_res$gdi_vec; bf_vec <- coal_res$bf_vec
  sa_gdi_vec <- coal_res$stream_a_gdi_vec; sb_oof_gdi_vec <- coal_res$stream_b_oof_gdi_vec; split_ari_vec <- coal_res$contig_split_ari_vec

  assign_df <- data.frame(
    genetic_sample_id = pass_df$genetic_sample_id,
    catalogNumber = ifelse(is.na(pass_df$catalogNumber) | !nzchar(pass_df$catalogNumber), NA_character_, pass_df$catalogNumber),
    population_id = pass_df$population_id, geno_predicted_taxon = pred_taxon, geno_posterior_prob = round(post_prob, 4),
    geno_margin = round(margin_vec, 4), genetic_cluster = gen_cluster, q_max = round(q_max, 4), q_admixture_json = q_json,
    is_geno_admixed = is_admixed, geno_parent_1 = p1, geno_parent_2 = p2,
    nearest_tree_sister_taxon = phylo_res$sample_metrics$nearest_tree_sister_taxon,
    patristic_dist_to_dubia = round(phylo_res$sample_metrics$patristic_dist_to_dubia, 6),
    replicate_pair_concordance = round(rep_conc, 4), hybrid_index_h = tri_res$hybrid_index_h,
    interspecific_ancestry_q12 = tri_res$q12, hybrid_generation_class = tri_res$hybrid_class,
    coancestry_cluster = coanc_full_cl, geno_coancestry_exclusive = geno_coanc_excl,
    geno_nearest_ref_dist = round(geno_near_ref_d, 6), geno_open_set_rejected = geno_open_rej,
    f_branch_max = fb_res$f_branch_max, f_branch_donor_taxon = fb_res$f_branch_donor_taxon,
    snaq_gamma_minor = cf_res$sample_gamma, coalescent_gdi = gdi_vec, bpp_introgression_bf = bf_vec,
    geno_stream_a_gdi = sa_gdi_vec, geno_stream_b_contig_oof_gdi = sb_oof_gdi_vec,
    geno_stream_b_ibd_p = rep(geno_ibd_p, nrow(pass_df)), geno_contig_split_ari = split_ari_vec,
    mmrr_beta_ibd = NA_real_, mmrr_beta_ibe = NA_real_, mmrr_p_ibe = NA_real_,
    public_backbone_clade = pub_eval$public_backbone_clade, public_phytop_ils_index = pub_eval$public_phytop_ils_index,
    public_phytop_ih_index = pub_eval$public_phytop_ih_index, stringsAsFactors = FALSE
  )

  extra_meta_cols <- c("typified_basionym", "concept_synonymy_status", "exsiccatae_key", "genbank_accession",
                       "coordinateUncertainty", "is_centroid_or_inst_coord", "coord_quarantine_reason", "is_open_or_hybrid_concept")
  assign_df$typified_basionym <- if ("typified_basionym" %in% names(pass_df)) as.character(pass_df$typified_basionym) else NA_character_
  assign_df$concept_synonymy_status <- if ("concept_synonymy_status" %in% names(pass_df)) as.character(pass_df$concept_synonymy_status) else NA_character_
  for (ec in setdiff(extra_meta_cols, c("typified_basionym", "concept_synonymy_status"))) {
    if (ec %in% names(pass_df)) assign_df[[ec]] <- pass_df[[ec]]
  }

  persist_fn <- if (exists("persist_step06_to_sqlite", mode = "function")) persist_step06_to_sqlite else if (exists("persist_step06_genomics_to_sqlite", mode = "function")) persist_step06_genomics_to_sqlite else NULL
  if (!isTRUE(opts$demo) && !is.null(persist_fn)) {
    tryCatch(persist_fn(assign_df, run_id = opts[["run-id"]], db_path = if (nzchar(eff_db_in)) eff_db_in else NULL, demo = FALSE),
             error = function(e) warning("[Step 06] SQLite persistence warning: ", e$message))
  }
  pass_land <- pass_ord; d_land <- d_ord
  if (exists("collapse_bio_replicates_step06", mode = "function")) {
    col_l <- collapse_bio_replicates_step06(pass_ord, d_mat = d_ord)
    if (col_l$n_collapsed > 0L) { pass_land <- col_l$pass_df; d_land <- col_l$d_mat }
  }
  land_res <- if ("out_dir" %in% names(formals(run_step06_landscape_genomics))) {
    run_step06_landscape_genomics(pass_land, d_land, db_path = eff_db_ro, run_id = opts[["run-id"]], demo = opts$demo, out_dir = out_dir)
  } else run_step06_landscape_genomics(pass_land, d_land, db_path = eff_db_ro, run_id = opts[["run-id"]], demo = opts$demo)
  if (nrow(land_res$summary_df) > 0L) {
    assign_df$mmrr_beta_ibd <- land_res$summary_df$mmrr_beta_ibd[1L]; assign_df$mmrr_beta_ibe <- land_res$summary_df$mmrr_beta_ibe[1L]; assign_df$mmrr_p_ibe <- land_res$summary_df$mmrr_p_ibe[1L]
  }
  congr_df <- .compute_posthoc_congruence(pass_df, d_mat, pco_coords, eff_db_ro, opts[["run-id"]], opts$demo)

  drop_dup_cols <- intersect(c("catalogNumber", "population_id", extra_meta_cols), names(samples_df))
  full_audit <- dplyr::left_join(samples_df, assign_df[, setdiff(names(assign_df), drop_dup_cols), drop = FALSE], by = "genetic_sample_id")
  if (!("typified_basionym" %in% names(full_audit))) full_audit$typified_basionym <- NA_character_
  if (!("concept_synonymy_status" %in% names(full_audit))) full_audit$concept_synonymy_status <- NA_character_
  m_pass <- match(full_audit$genetic_sample_id, pass_df$genetic_sample_id)
  for (mcol in c("public_plastome_match", "public_its_match", "waxy_lineage_match")) {
    if (!(mcol %in% names(full_audit))) full_audit[[mcol]] <- NA_character_
    ev_v <- if (!is.null(pub_eval[[mcol]])) as.character(pub_eval[[mcol]]) else rep(NA_character_, nrow(pass_df))
    has_ev <- !is.na(m_pass) & !is.na(ev_v[m_pass]) & nzchar(ev_v[m_pass])
    if (any(has_ev)) full_audit[[mcol]][has_ev] <- ev_v[m_pass[has_ev]]
  }
  full_audit <- reconcile_step06_cytonuclear_discordance(full_audit, assign_df = assign_df, placement_df = pub_eval$placement_df)
  persist_df <- assign_df
  m_fa <- match(persist_df$genetic_sample_id, full_audit$genetic_sample_id)
  for (pcol in intersect(c("cytonuclear_discordant", "public_plastome_match", "public_its_match", "waxy_lineage_match", extra_meta_cols), names(full_audit))) {
    persist_df[[pcol]] <- full_audit[[pcol]][m_fa]
  }
  if (!isTRUE(opts$demo) && !is.null(persist_fn)) {
    tryCatch(persist_fn(persist_df, run_id = opts[["run-id"]], db_path = if (nzchar(eff_db_in)) eff_db_in else NULL, demo = FALSE),
             error = function(e) warning("[Step 06] SQLite persistence warning: ", e$message))
  }

  foc_sc <- trimws(as.character(opts[["focal-taxon"]]))
  n_foc_s <- if (nzchar(foc_sc)) sum(tolower(pass_df$species_standardized) == tolower(foc_sc), na.rm = TRUE) else nrow(pass_df)
  metrics_df <- data.frame(
    n_samples_total = nrow(samples_df), n_samples_pass = nrow(pass_df), n_reference_anchors = length(ref_idx),
    n_novel_queries = sum(as.integer(pass_df$is_putative_novel_or_hybrid_query) == 1L, na.rm = TRUE), n_loci_retained = ncol(dos_mat),
    optimal_k_pam = best_k, pam_silhouette = if (is.finite(best_sil)) round(best_sil, 4) else NA_real_,
    selected_k_cross_entropy = if (length(ce_res$selected_k_cross_entropy) > 0L && is.finite(ce_res$selected_k_cross_entropy)) round(as.numeric(ce_res$selected_k_cross_entropy), 6) else NA_real_,
    selected_shrinkage_lambda = round(as.numeric(full_model$lambda_shrink), 4),
    selected_oof_temperature = round(as.numeric(oof_temp), 4),
    loro_cv_accuracy = round(loro_acc, 4), loro_cv_kappa = round(loro_kappa, 4), loro_cv_logloss = round(loro_logloss, 4),
    mean_replicate_concordance = round(mean(rep_conc, na.rm = TRUE), 4),
    active_genomic_tier = "Tier_1_NextRAD_PopGen", focal_taxon_scoped = foc_sc, n_focal_samples = as.integer(n_foc_s),
    barcode_gap_ratio = NA_real_, focal_monophyly_status = NA_character_, sampling_gap_flag = 0L, stringsAsFactors = FALSE
  )
  sens_df <- if (exists("evaluate_uniform_diploid_sensitivity_r", mode = "function")) evaluate_uniform_diploid_sensitivity_r(pass_df, dos_mat, d_ord, ord_idx, locus_w, best_k, ce_res$selected_k_cross_entropy, loro_acc, parsed_dir, out_dir, tables_dir = tables_dir) else NULL

  out_csvs <- list(
    "genomic_assignments.csv" = full_audit, "genomic_clade_cohesion_summary.csv" = phylo_res$clade_summary,
    "genomic_model_metrics.csv" = metrics_df, "admixture_k_model_selection.csv" = ce_res$table_df,
    "genomic_multimodal_congruence_summary.csv" = congr_df, "coancestry_matrix_finerad.csv" = coanc_res$coanc_df,
    "hybrid_index_q12_triangle.csv" = tri_res$triangle_df, "introgressive_fbranch_summary.csv" = fb_res$fbranch_df,
    "quartet_concordance_factors_snps2cf.csv" = cf_res$cf_df, "landscape_mmrr_feems_summary.csv" = land_res$summary_df
  )
  for (fn in names(out_csvs)) readr::write_csv(out_csvs[[fn]], file.path(out_dir, fn), na = "")
  mmrr_sel_p <- file.path(out_dir, "mmrr_model_selection.csv")
  if (!is.null(land_res$mmrr_models_df) && is.data.frame(land_res$mmrr_models_df) && nrow(land_res$mmrr_models_df) > 0L) readr::write_csv(land_res$mmrr_models_df, mmrr_sel_p, na = "")
  if (nrow(land_res$feems_edges_df) > 0L) readr::write_csv(land_res$feems_edges_df, file.path(out_dir, "feems_migration_edges.csv"), na = "")
  q_aff_src <- file.path(parsed_dir, "query_paraloss1272_nuclear_affinity.csv")
  q_aff_dst <- file.path(out_dir, "query_paraloss1272_nuclear_affinity.csv")
  if (file.exists(q_aff_src) && normalizePath(q_aff_src, mustWork = FALSE) != normalizePath(q_aff_dst, mustWork = FALSE)) file.copy(q_aff_src, q_aff_dst, overwrite = TRUE)
  gap_t1 <- if (nrow(v_df_s6) > 0L && exists("build_genomic_sampling_gap_recommendations", mode = "function")) build_genomic_sampling_gap_recommendations(v_df_s6, assign_df = full_audit, focal_std = foc_sc, active_taxa = run_v_taxa) else data.frame()
  if (nrow(gap_t1) > 0L) readr::write_csv(gap_t1, file.path(out_dir, "genomic_sampling_gap_recommendations.csv"), na = "")
  if (exists("dispatch_step06_evolutionary_mode_r", mode = "function")) {
    fb_max_v <- if (is.data.frame(fb_res$fbranch_df) && "f_branch" %in% names(fb_res$fbranch_df) && any(is.finite(fb_res$fbranch_df$f_branch))) max(fb_res$fbranch_df$f_branch, na.rm = TRUE) else NA_real_
    dispatch_step06_evolutionary_mode_r(pass_df, dos_mat, mode = .resolve_first_nonempty(opts[["evolutionary-mode"]], "auto"), bauplan_id = Sys.getenv("PLANTMATICS_BAUPLAN_ID", unset = ""), fbranch_max = fb_max_v, out_dir = out_dir)
  }
  if (nzchar(tables_dir) && normalizePath(tables_dir, mustWork = FALSE) != normalizePath(out_dir, mustWork = FALSE)) {
    dir.create(tables_dir, recursive = TRUE, showWarnings = FALSE)
    tbl_csvs <- c(out_csvs[1:5], list("public_backbone_concordance.csv" = pub_eval$concordance_df, "public_organellar_placement.csv" = pub_eval$placement_df))
    if (is.data.frame(pub_eval$patristic_matrix_df) && nrow(pub_eval$patristic_matrix_df) >= 2L) tbl_csvs[["public_backbone_patristic_matrix.csv"]] <- pub_eval$patristic_matrix_df
    if (is.data.frame(pub_eval$backbone_placement_df) && nrow(pub_eval$backbone_placement_df) > 0L) tbl_csvs[["public_backbone_placement.csv"]] <- pub_eval$backbone_placement_df
    if (nrow(gap_t1) > 0L) tbl_csvs[["genomic_sampling_gap_recommendations.csv"]] <- gap_t1
    for (fn in names(tbl_csvs)) readr::write_csv(tbl_csvs[[fn]], file.path(tables_dir, fn), na = "")
    for (cp_fn in c("landscape_mmrr_feems_summary.csv", "mmrr_model_selection.csv", "ploidy_prior_sensitivity_audit.csv", "query_paraloss1272_nuclear_affinity.csv")) {
      if (file.exists(file.path(out_dir, cp_fn))) file.copy(file.path(out_dir, cp_fn), file.path(tables_dir, cp_fn), overwrite = TRUE)
    }
  }
  if (!is.null(s06_ckey) && exists("save_step06_phylo_cache_r", mode = "function")) save_step06_phylo_cache_r(s06_ckey, out_dir = out_dir, persist_df = persist_df, raw_geno_dir = raw_geno_dir, demo = isTRUE(opts$demo))

  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
  fig_a <- .resolve_first_nonempty(opts[["figure-a"]], file.path(fig_dir, "fig06a_genomic_pcoa_tree_concordance.png"))
  fig_b <- .resolve_first_nonempty(opts[["figure-b"]], file.path(fig_dir, "fig06b_reticulation_gdi_landscape.png"))
  fig_c <- .resolve_first_nonempty(opts[["figure-c"]], file.path(fig_dir, "fig06c_cytonuclear_paralog_cytotype_audit.png"))
  pass_df$coancestry_cluster <- coanc_full_cl
  skip_f6 <- if (exists("is_packera_skip_figures", mode = "function")) is_packera_skip_figures() else identical(trimws(Sys.getenv("PLANTMATICS_SKIP_FIGURES", unset = Sys.getenv("PLANTMATICS_SKIP_FIGURES", unset = ""))), "1")
  if (!skip_f6) {
    run_f6 <- function(fi) {
      if (fi == 1L) render_fig06a_genomic_pcoa_tree_png(fig_a, pass_df, assign_df, q_mat, eig_pct, phylo_res$tree, congr_df, eff_db_ro, opts[["run-id"]], focal_taxon = foc_sc, intraspecific_mode = isTRUE(opts[["intraspecific-mode"]]))
      else if (fi == 2L) render_fig06b_reticulation_gdi_png(fig_b, tri_res$triangle_df, fb_res$fbranch_df, gdi_df, land_res$feems_edges_df, land_res$summary_df, organellar_placement_df = pub_eval$placement_df, focal_taxon = foc_sc, intraspecific_mode = isTRUE(opts[["intraspecific-mode"]]), coanc_df = coanc_res$coanc_df)
      else render_fig06c_cytonuclear_paralog_cytotype_png(fig_c, parsed_dir, out_dir, full_audit, pub_concordance_df = pub_eval$concordance_df, organellar_placement_df = pub_eval$placement_df, db_path = eff_db_ro)
    }
    f6_unmocked <- identical(render_fig06a_genomic_pcoa_tree_png, .S06_ORIG_FA) && identical(render_fig06b_reticulation_gdi_png, .S06_ORIG_FB) && identical(render_fig06c_cytonuclear_paralog_cytotype_png, .S06_ORIG_FC)
    nw_f6 <- if ((sink.number() == 0L || identical(trimws(Sys.getenv("PLANTMATICS_ALLOW_SINK_PARALLEL", unset = "")), "1")) && f6_unmocked && exists("plantmatics_par_lapply", mode = "function") && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(3L, 3L) else 1L
    if (nw_f6 > 1L) plantmatics_par_lapply(1:3, run_f6, mc.cores = nw_f6) else lapply(1:3, run_f6)
  }

  message(sprintf("[Step 06/07] Phylogenomics complete: %d/%d passing | LORO acc=%.3f kappa=%.3f | M/P conc=%.4f | median gdi=%.3f",
                  nrow(pass_df), nrow(samples_df), ifelse(is.finite(loro_acc), loro_acc, NA_real_), ifelse(is.finite(loro_kappa), loro_kappa, NA_real_),
                  ifelse(is.finite(mean(rep_conc, na.rm = TRUE)), mean(rep_conc, na.rm = TRUE), NA_real_), ifelse(any(is.finite(gdi_vec)), stats::median(gdi_vec, na.rm = TRUE), NA_real_)))
  invisible(assign_df)
}

main <- function(cli_args = commandArgs(trailingOnly = TRUE)) run_step06_genomic_phylogenomics(parse_step06_args(cli_args))
if (sys.nframe() == 0L) main()
