#!/usr/bin/env Rscript
# Script: 04_gmm_morphotools.R - Packera Morphometrics Pipeline (NCU)
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
suppressPackageStartupMessages({
  .s04_pkgs <- c("MASS", "mclust", "clustvarsel", "RRPP", "vegan", "dplyr", "readr", "tibble", "optparse")
  if (!identical(Sys.getenv("PLANTMATICS_SKIP_FIGURES", ""), "1")) .s04_pkgs <- c(.s04_pkgs, "ggplot2")
  for (pkg in .s04_pkgs) if (requireNamespace(pkg, quietly = TRUE)) library(pkg, character.only = TRUE)
})

# 1. Source Step 04 Modules & CLI Argument Parsing
.s04_dirs <- unique(c("plantmatics/morphometrics/gmm_cda", dirname(c(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), unlist(lapply(sys.frames(), function(fr) fr$ofile))))))
if (!exists("pm_source", mode = "function")) for (.pmp in unique(c("plantmatics/core/r_bridge/pm_source.R", file.path(.s04_dirs, "..", "..", "core", "r_bridge", "pm_source.R")))) if (!is.na(.pmp) && nzchar(.pmp) && file.exists(.pmp)) { source(.pmp); break }
.src_s04 <- function(rel, sym = NULL, force = FALSE) {
  if (!force && !is.null(sym) && exists(sym, mode = "function")) return(invisible(TRUE))
  if (exists("pm_source", mode = "function")) return(pm_source(rel, guard_syms = if (force || is.null(sym)) character(0) else sym, self_dirs = .s04_dirs, local_env = .GlobalEnv))
  for (.p in unique(c(file.path("plantmatics", rel), file.path(.s04_dirs, basename(rel))))) if (!is.na(.p) && nzchar(.p) && file.exists(.p)) { source(.p); return(invisible(TRUE)) }
  invisible(FALSE)
}
.src_s04("morphometrics/pub_figures_utils.R", "compute_spatial_balance_weights")
.src_s04("morphometrics/authority_weighting_utils.R", "compute_empirical_bayes_authority_weights")
.src_s04("morphometrics/plasticity_mitigation_utils.R", "merge_plastic_gmm_components_ridgeline")
.src_s04("morphometrics/gmm_icl_bootstrap_utils.R", "apply_gmm_icl_bootstrap_gate")
.src_s04("core/db_utils.R", "fetch_step04_morphometrics_from_db")
.src_s04("morphometrics/step04_allometry_merger_utils.R", "load_step04_morphometrics_config")
.src_s04("morphometrics/step04_trait_projection_utils.R", "prepare_step04_standardized_features"); .src_s04("morphometrics/step04_batch_quarantine_utils.R", "is_step04_visual_batch_trait"); .src_s04("morphometrics/step04_bench_micro_mfa_utils.R", "merge_micro_and_bench_blocks_step04_r"); .src_s04("morphometrics/step04_audit_zscore_ramet_utils.R", "chisq_wilson_hilferty_z_r"); .src_s04("morphometrics/dissected_leaf_utils.R", "quarantine_cauline_only_basal_cols_r"); .src_s04("morphometrics/step04_dual_stream_utils.R", "select_step04_stream_b_gmm_matrix_r")

.basal_primary_mask <- function(df) if ("morph_tier_source" %in% names(df)) is.na(df$morph_tier_source) | !(df$morph_tier_source %in% c("Cauline_Only_Fallback", "Transitional_Passive")) else rep(TRUE, nrow(df))
.is_non_novel_s04 <- function(df) {
  m <- rep(TRUE, nrow(df)); if ("concept_synonymy_status" %in% names(df)) m <- m & (is.na(df$concept_synonymy_status) | trimws(as.character(df$concept_synonymy_status)) != "Putative_Novel_Query")
  if ("species_standardized" %in% names(df)) m <- m & (is.na(df$species_standardized) | !grepl("^Packera[[:space:]]+sp\\.?[[:space:]]+nov\\.?$", trimws(as.character(df$species_standardized)), ignore.case = TRUE)); m
}
.write_atomic_csv_s04 <- function(d, path, use_dt = FALSE, na = "NA") {
  if (is.null(path) || !nzchar(path)) return(invisible(NULL))
  if (exists("write_packera_csv_atomic", mode = "function")) return(write_packera_csv_atomic(d, path, use_dt = use_dt, na = na))
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE); tmp <- paste0(path, ".", Sys.getpid(), ".tmp")
  if (use_dt && requireNamespace("data.table", quietly = TRUE)) data.table::fwrite(d, file = tmp, na = na, quote = "auto", logical01 = FALSE) else write.csv(d, file = tmp, row.names = FALSE, na = na)
  file.rename(tmp, path)
}

parse_args_robust <- function(cli_args = commandArgs(trailingOnly = TRUE)) {
  cfg <- if (exists("load_step04_morphometrics_config", mode = "function")) load_step04_morphometrics_config() else list(correct_allometry = "auto", allometry_r2_threshold = 0.10, num_pcs = 5L, max_k = 8L, random_seed = 42L)
  defs <- list(vouchers = "data/tables/curated_vouchers.csv", harmonics = "data/tables/leaf_efa_harmonics.csv", reproductive = "data/tables/voucher_reproductive_metrics.csv", outline_only = FALSE,
               correct_allometry = cfg$correct_allometry, allometry_report = "outputs/reports/allometry_significance_audit.csv", allometry_pairwise = "outputs/reports/allometry_pairwise_trajectories.csv",
               allometry_plot = "outputs/figures/fig04a_foliar_allometry_audit.png", use_clustvarsel = FALSE, output_flags = "data/tables/morphometric_flags.csv",
               output_plot = "outputs/figures/fig04b_gmm_cda_morphometrics.png", ecoregion_plot = "outputs/figures/fig04c_ecoregion_and_batch_audit.png", output_report = "outputs/reports/gmm_bayes_factors_summary.csv",
               output_batch_audit = "outputs/reports/institutional_batch_effect_audit.csv", max_k = cfg$max_k, num_pcs = cfg$num_pcs, permutations = 999L, seed = cfg$random_seed, intraspecific_mode = FALSE, focal_taxon = "", morph_plan = "", morph_stage_dir = "")
  if (requireNamespace("optparse", quietly = TRUE)) {
    mo <- optparse::make_option
    ol <- list(mo(c("-v","--vouchers"), type="character", default=defs$vouchers), mo(c("-e","--harmonics"), type="character", default=defs$harmonics), mo(c("-m","--reproductive"), type="character", default=defs$reproductive), mo("--outline-only", action="store_true", default=FALSE),
               mo("--correct-allometry", type="character", default=defs$correct_allometry), mo("--allometry-report", type="character", default=defs$allometry_report), mo("--allometry-pairwise", type="character", default=defs$allometry_pairwise), mo("--allometry-plot", type="character", default=defs$allometry_plot),
               mo("--use-clustvarsel", action="store_true", default=FALSE), mo(c("-f","--output-flags"), type="character", default=defs$output_flags), mo(c("-p","--output-plot"), type="character", default=defs$output_plot), mo("--ecoregion-plot", type="character", default=defs$ecoregion_plot), mo(c("-r","--output-report"), type="character", default=defs$output_report),
               mo(c("-b","--output-batch-audit"), type="character", default=defs$output_batch_audit), mo(c("-k","--max-k"), type="integer", default=defs$max_k), mo(c("-d","--num-pcs"), type="integer", default=defs$num_pcs), mo("--permutations", type="integer", default=defs$permutations),
               mo("--seed", type="integer", default=defs$seed), mo("--intraspecific-mode", action="store_true", default=FALSE), mo("--focal-taxon", type="character", default=""), mo("--morph-plan", type="character", default=""), mo("--morph-stage-dir", type="character", default=""))
    opts <- optparse::parse_args(optparse::OptionParser(usage = "%prog [options]", option_list = ol), args = cli_args); names(opts) <- gsub("-", "_", names(opts)); return(opts)
  }
  opts <- if (exists(".parse_step04_cli_fallback", mode = "function")) .parse_step04_cli_fallback(cli_args, defs) else defs
  ep_eq <- grep("^--ecoregion-plot=", as.character(cli_args), value = TRUE); ep_i <- match("--ecoregion-plot", as.character(cli_args))
  if (length(ep_eq) > 0L) opts$ecoregion_plot <- sub("^--ecoregion-plot=", "", ep_eq[1L]) else if (!is.na(ep_i) && ep_i < length(cli_args)) opts$ecoregion_plot <- as.character(cli_args[ep_i + 1L])
  opts
}
discover_sorted_morph_cols <- function(x, pattern, require_finite = TRUE) {
  nms <- if (is.data.frame(x) || is.matrix(x)) colnames(x) else as.character(x); hits <- grep(pattern, nms, value = TRUE)
  if (length(hits) > 1L) hits <- hits[order(suppressWarnings(as.integer(gsub("[^0-9]", "", hits))), hits)]
  if (isTRUE(require_finite) && (is.data.frame(x) || is.matrix(x)) && length(hits) > 0L) hits <- hits[vapply(hits, function(cl) any(is.finite(suppressWarnings(as.numeric(if (is.data.frame(x)) x[[cl]] else x[, cl])))), logical(1))]
  hits
}
# 2. Foliar Allometry Multivariate Testing & Residual Correction
test_and_correct_allometry <- function(morpho_df, correct_mode = "auto", permutations = 999, seed = 42, r2_threshold = 0.10, output_report = "outputs/reports/allometry_significance_audit.csv", output_plot = "outputs/figures/fig04a_foliar_allometry_audit.png", output_pairwise = "outputs/reports/allometry_pairwise_trajectories.csv") {
  message("=== Foliar Allometry Assessment (Multivariate Size vs. Shape Covariation) ===")
  sym_names <- c(discover_sorted_morph_cols(morpho_df, "^A[0-9]+$"), discover_sorted_morph_cols(morpho_df, "^D[0-9]+$"))
  coh_res <- .resolve_step04_allometry_cohort(morpho_df, sym_names); valid_idx <- coh_res$valid_idx; scale_tier <- coh_res$scale_tier
  skip_figs_04a <- identical(tolower(trimws(Sys.getenv("PLANTMATICS_SKIP_FIGURES", ""))), "1")
  if (length(valid_idx) < 10L) {
    if (!skip_figs_04a && !exists("render_allometry_diagnostic_png", mode = "function")) .src_s04("morphometrics/pub_figures_utils.R")
    plot_fn_s04 <- if (!skip_figs_04a && exists("render_allometry_diagnostic_png", mode = "function")) function(...) render_allometry_diagnostic_png(..., scale_tier = scale_tier, corrected = FALSE) else NULL
    anova_df <- .emit_insufficient_allometry_audit(coh_res$plot_df, output_report, if (skip_figs_04a) "" else output_plot, .write_atomic_csv_s04, plot_fn_s04)
    return(list(morpho_matrix = NULL, corrected = FALSE, anova_table = anova_df, df = morpho_df))
  }
  sub_df <- morpho_df[valid_idx, , drop = FALSE]; sub_df$log_centsize <- coh_res$log_centsize_vec[valid_idx]; sub_df$scientificName <- factor(standardize_packera_taxon(as.character(if ("species_standardized" %in% names(sub_df)) sub_df$species_standardized else sub_df$scientificName)))
  is_basal_primary <- .basal_primary_mask(sub_df)
  anc_allom <- select_adaptive_reference_anchors(sub_df, feature_matrix = as.matrix(sub_df[, sym_names[seq_len(min(4L, length(sym_names)))], drop = FALSE]), taxon_col = "scientificName")
  sub_df$is_promoted_bronze <- anc_allom$is_promoted_bronze; sub_df$authority_weight <- compute_authority_precision_weights(sub_df, active_mask = anc_allom$active_mask)
  gold_mask <- anc_allom$active_mask & !is.na(sub_df$scientificName) & is_basal_primary
  sub_df$spatial_balance_weight <- compute_spatial_balance_weights(sub_df, active_mask = gold_mask, recompute = TRUE); sub_df$eff_weight <- sub_df$authority_weight * sub_df$spatial_balance_weight
  min_sp <- min(2L, length(unique(stats::na.omit(sub_df$scientificName))))
  gold_df <- if (sum(gold_mask) >= 6 && length(unique(stats::na.omit(sub_df$scientificName[gold_mask]))) >= min_sp) sub_df[gold_mask, , drop = FALSE] else if (sum(is_basal_primary) >= 6) sub_df[is_basal_primary, , drop = FALSE] else sub_df
  if (all(gold_df$eff_weight <= 0)) gold_df$eff_weight <- 1.0
  gold_df$scientificName <- droplevels(factor(gold_df$scientificName)); Y <- as.matrix(gold_df[, sym_names, drop = FALSE]); set.seed(seed)
  an_res <- .compute_step04_allometry_anova_r(Y, gold_df, permutations); anova_df <- an_res$anova_df; pw_df <- an_res$pw_df
  if (!is.null(pw_df)) .write_atomic_csv_s04(pw_df, output_pairwise)
  anova_df$Term <- gsub("^Residuals$", "Residual", anova_df$Term); if ("Total" %in% anova_df$Term) anova_df$R2[anova_df$Term == "Total"] <- 1.0
  anova_df <- anova_df[, intersect(c("Term", "Df", "SumOfSqs", "R2", "F", "p_value"), names(anova_df)), drop = FALSE]
  sz_r <- anova_df[grepl("^log_centsize$", anova_df$Term, ignore.case = TRUE), ]; r2_size <- if (nrow(sz_r) > 0 && is.finite(sz_r$R2[1])) sz_r$R2[1] else 0.0; p_size <- if (nrow(sz_r) > 0 && is.finite(sz_r$p_value[1])) sz_r$p_value[1] else 1.0
  in_r <- anova_df[grepl("log_centsize:scientificName|scientificName:log_centsize", anova_df$Term, ignore.case = TRUE), ]; r2_int <- if (nrow(in_r) > 0 && is.finite(in_r$R2[1])) in_r$R2[1] else 0.0; p_int <- if (nrow(in_r) > 0) in_r$p_value[1] else NA_real_
  eff_weight <- gold_df$eff_weight; used_pc1_fb <- FALSE
  if (nlevels(gold_df$scientificName) >= 2 && (is.na(p_int) || !is.finite(p_int)) && "PC1" %in% names(gold_df)) {
    pf <- tryCatch(stats::lm(PC1 ~ log_centsize * scientificName, data = gold_df, weights = eff_weight), error = function(e) NULL); if (!is.null(pf)) { ap <- stats::anova(pf); p_int <- ap[["Pr(>F)"]][grep(":", rownames(ap))[1]]; used_pc1_fb <- TRUE }
  }
  if (is.na(p_int) || !is.finite(p_int)) p_int <- 1.0; correct_flag <- tolower(trimws(as.character(correct_mode))); slopes_homogeneous <- p_int > 0.05
  anova_df$Slopes_Homogeneous <- ifelse(grepl("log_centsize:scientificName|scientificName:log_centsize", anova_df$Term, ignore.case = TRUE), slopes_homogeneous, NA); anova_df$Scale_Tier <- scale_tier
  if (!is.null(output_report) && nzchar(output_report)) { .write_atomic_csv_s04(anova_df, output_report); message("Allometry significance audit report exported -> ", output_report) }
  message(sprintf("Klingenberg (2016) Homogeneity of Allometric Slopes (%s): R2_int = %.4f, p_int = %.4f (homogeneous = %s)", ifelse(used_pc1_fb, "PC1 ~ log_centsize * taxon fallback", "Y ~ log_centsize * taxon"), r2_int, p_int, slopes_homogeneous))
  fit_within <- if (nlevels(gold_df$scientificName) >= 2L) stats::lm(Y ~ log_centsize + scientificName, data = gold_df, weights = eff_weight) else stats::lm(Y ~ log_centsize, data = gold_df, weights = eff_weight)
  w_al <- if (exists(".compute_within_allom_deme_rrpp_r", mode = "function")) .compute_within_allom_deme_rrpp_r(Y, gold_df, eff_weight, fit_within, permutations = permutations, seed = seed) else list(r2_within = r2_size, p_within = p_size)
  r2_within <- w_al$r2_within; p_within <- w_al$p_within
  should_correct <- (correct_flag %in% c("true", "1", "yes", "force")) || (correct_flag == "auto" && identical(scale_tier, "verified_ruler") && is.finite(r2_within) && r2_within >= r2_threshold && is.finite(p_within) && p_within < 0.05 && (nlevels(gold_df$scientificName) < 2L || isTRUE(slopes_homogeneous)))
  beta_within <- stats::coef(fit_within)["log_centsize", ]; beta_within[is.na(beta_within)] <- 0.0; ref_mean_cs <- stats::weighted.mean(gold_df$log_centsize, w = eff_weight, na.rm = TRUE)
  Y_ref_adj <- Y - outer(gold_df$log_centsize - ref_mean_cs, beta_within); active_cols <- which(apply(Y_ref_adj, 2, stats::var, na.rm = TRUE) > 1e-8); if (length(active_cols) == 0L) active_cols <- seq_len(ncol(Y_ref_adj))
  wt_rc <- stats::cov.wt(Y_ref_adj[, active_cols, drop = FALSE], wt = eff_weight, center = TRUE); eig_r <- eigen(wt_rc$cov, symmetric = TRUE)
  colnames(eig_r$vectors) <- paste0("PC", seq_len(ncol(eig_r$vectors))); rownames(eig_r$vectors) <- sym_names[active_cols]
  Y_all <- as.matrix(sub_df[, sym_names, drop = FALSE]); Y_adj <- Y_all - outer(sub_df$log_centsize - ref_mean_cs, beta_within)
  X_adj_c <- sweep(Y_adj[, active_cols, drop = FALSE], 2L, wt_rc$center, "-")
  sg_idx <- if (sum(gold_mask) >= 3L) which(gold_mask) else if (sum(anc_allom$active_mask) >= 3L) which(anc_allom$active_mask) else seq_len(nrow(sub_df))
  for (j in seq_len(ncol(eig_r$vectors))) {
    sc_j <- as.numeric(X_adj_c[sg_idx, , drop = FALSE] %*% eig_r$vectors[, j]); pc_nm <- paste0("PC", j)
    ref_j <- if (pc_nm %in% names(sub_df) && sum(is.finite(suppressWarnings(as.numeric(sub_df[[pc_nm]][sg_idx])))) >= 3L) suppressWarnings(as.numeric(sub_df[[pc_nm]][sg_idx])) else if (j == 1L && ("A1" %in% names(sub_df))) -suppressWarnings(as.numeric(sub_df$A1[sg_idx])) else NULL
    if (!is.null(ref_j) && sum(is.finite(sc_j) & is.finite(ref_j)) >= 3L && stats::sd(sc_j, na.rm = TRUE) > 1e-10 && stats::sd(ref_j, na.rm = TRUE) > 1e-10) {
      r_sg <- suppressWarnings(stats::cor(sc_j, ref_j, use = "complete.obs"))
      if (is.finite(r_sg) && r_sg < 0.0) eig_r$vectors[, j] <- -eig_r$vectors[, j]
    }
  }
  pca_resids <- structure(list(sdev = sqrt(pmax(eig_r$values, 0)), rotation = eig_r$vectors, center = wt_rc$center, scale = FALSE, x = X_adj_c %*% eig_r$vectors), class = "prcomp")
  sub_df$PC1_raw <- sub_df$PC1; sub_df$PC2_raw <- sub_df$PC2; sub_df$PC1_corrected <- round(pca_resids$x[, 1], 6); sub_df$PC2_corrected <- if (ncol(pca_resids$x) >= 2L) round(pca_resids$x[, 2], 6) else 0.0
  if (exists("store_step04_within_taxon_allometry_residuals", mode = "function")) morpho_df <- store_step04_within_taxon_allometry_residuals(morpho_df, sub_df, gold_df, valid_idx, sym_names, active_cols, beta_within, pca_resids, eff_weight, should_correct, output_report)
  message(sprintf("[INFO] Foliar allometry (%s; R2_within = %.2f, p_within = %.4f, scale_tier = %s): primary shape PCs preserved.", ifelse(should_correct, "within-taxon allom_resid_* stored", "unadjusted"), r2_within, p_within, scale_tier))
  morpho_matrix_for_gmm <- Y_all
  if (!skip_figs_04a && !is.null(output_plot) && nzchar(output_plot)) {
    if (!exists("render_allometry_diagnostic_png", mode = "function")) .src_s04("morphometrics/pub_figures_utils.R")
    if (exists("render_allometry_diagnostic_png", mode = "function")) { render_allometry_diagnostic_png(sub_df, r2_size, p_size, r2_int, output_plot, p_int = p_int, r2_within = r2_within, p_within = p_within, scale_tier = scale_tier, corrected = should_correct); message("Shape allometry regression plot saved -> ", output_plot) }
  }
  list(morpho_matrix = morpho_matrix_for_gmm, corrected = should_correct, beta_within = beta_within, r2_size = r2_size, p_size = p_size, r2_within = r2_within, p_within = p_within, r2_interaction = r2_int, p_interaction = p_int, anova_table = anova_df, pairwise_table = pw_df, df = morpho_df)
}

# 3. Gaussian Mixture Modeling & Deviance-Scale 2*ln(BF) Testing (fit_gmm_em_pure in step04_allometry_merger_utils.R)
run_gmm_cluster_analysis <- function(df, feature_cols, max_k = 8, use_clustvarsel = FALSE, intraspecific_mode = FALSE, seed = 42L, mfa_blocks = NULL) {
  feature_cols <- intersect(as.character(feature_cols), names(df)); pc_guard_cols <- grep("^PC[0-9]+$", feature_cols, value = TRUE); non_pc_gmm <- setdiff(feature_cols, pc_guard_cols)
  has_pc_g <- if (length(pc_guard_cols) > 0L) complete.cases(df[, pc_guard_cols, drop = FALSE]) else rep(FALSE, nrow(df))
  has_ect_g <- if (length(non_pc_gmm) > 0L) rowSums(is.finite(as.matrix(df[, non_pc_gmm, drop = FALSE]))) >= min(2L, length(non_pc_gmm)) else rep(FALSE, nrow(df))
  valid_rows <- which((has_pc_g | has_ect_g) & .basal_primary_mask(df)); N_valid <- length(valid_rows)
  if (N_valid < 3) return(list(classification = rep(NA_integer_, nrow(df)), uncertainty = rep(NA_real_, nrow(df)), best_k = 1, model_name = "None", selected_features = feature_cols,
                               bic_table = data.frame(K = seq_len(max_k), BIC = NA_real_, Two_Delta_BIC = NA_real_, ICL = NA_real_, Delta_ICL_vs_Null = NA_real_, Boot_LRT_Stat_K1_vs_K2 = NA_real_, Boot_LRT_P_K1_vs_K2 = NA_real_, Boot_LRT_Stat_prev = NA_real_, Boot_LRT_P_prev = NA_real_, Evidence = "Inconclusive", optimal_K_raw = 1L, optimal_K_merged = 1L, selected_model = "None", stringsAsFactors = FALSE)))
  sub_v <- df[valid_rows, , drop = FALSE]; is_basal_primary <- .basal_primary_mask(sub_v)
  anc_gmm <- select_adaptive_reference_anchors(sub_v, feature_matrix = as.matrix(sub_v[, feature_cols, drop = FALSE]), taxon_col = "species_standardized")
  cl_act_g <- if (!is.null(anc_gmm$clustering_active_mask)) anc_gmm$clustering_active_mask else anc_gmm$active_mask
  ref_cand <- cl_act_g & !anc_gmm$is_confident_label_noise & is_basal_primary & .is_non_novel_s04(sub_v)
  if (sum(ref_cand, na.rm = TRUE) < 6L) ref_cand <- if (sum(is_basal_primary & .is_non_novel_s04(sub_v)) >= 6L) (is_basal_primary & .is_non_novel_s04(sub_v)) else .is_non_novel_s04(sub_v)
  keep_comp <- vapply(feature_cols, function(fc) (fc %in% pc_guard_cols) || (mean(is.finite(suppressWarnings(as.numeric(sub_v[[fc]][ref_cand])))) >= 0.70), logical(1))
  if (sum(keep_comp) >= 2L) feature_cols <- feature_cols[keep_comp]
  X <- as.matrix(sub_v[, feature_cols, drop = FALSE]); storage.mode(X) <- "double"
  if (exists("impute_matrix_iterative_pca_r", mode = "function")) X <- impute_matrix_iterative_pca_r(X, ref_mask = ref_cand) else for (j in seq_len(ncol(X))) if (any(is.na(X[, j]))) X[is.na(X[, j]), j] <- if (any(!is.na(X[ref_cand, j]))) stats::median(X[ref_cand, j], na.rm = TRUE) else 0.0
  if (exists("screen_gmm_point_mass_columns", mode = "function")) X <- X[, screen_gmm_point_mass_columns(X, ref_cand), drop = FALSE]
  seed_i <- as.integer(if (!is.null(seed) && is.finite(seed)) seed else 42L); set.seed(seed_i); best_k <- 1; best_name <- "Full_Covariance_EM"; bic_table <- NULL; bic_raw_mat <- NULL; pure_res <- NULL; cls_sub <- NULL; unc_sub <- NULL; did_merge <- FALSE; did_icl_collapse <- FALSE; msr_boot_p <- NA_real_
  is_intra_gmm <- isTRUE(intraspecific_mode) || (length(unique(stats::na.omit(df$species_standardized[.is_non_novel_s04(df)]))) < 2L); cfg_v2 <- if (exists("load_step04_v2_config", mode = "function")) load_step04_v2_config() else list(ridge_intraspecific_max = 0.75)
  ds_sel <- select_step04_stream_b_gmm_matrix_r(X, sub_v, df, ref_cand, pc_guard_cols, has_pc_g, valid_rows, mfa_blocks, is_intra_gmm, use_clustvarsel, max_k, seed_i)
  X <- ds_sel$X; selected_cols <- ds_sel$selected_cols; core_idx <- ds_sel$core_idx; core_mask <- ds_sel$core_mask; stream_b_vars <- ds_sel$stream_b_selected_vars
  X_pcs <- X; X_core <- X_pcs[core_idx, , drop = FALSE]; eff_k <- max(2L, min(as.integer(max_k), nrow(X_core) - 1L, if (is_intra_gmm) max(3L, as.integer(floor(nrow(X_core) / 12L))) else (nrow(X_core) - 1L)))
  modelNames <- if ((nrow(X_core) / ncol(X_pcs)) < 5.0) c("EII", "VII", "EEI", "VEI", "EVI", "VVI") else if (nrow(X_core) <= 250L || (nrow(X_core) / ncol(X_pcs)) < 15.0) c("EII", "VII", "EEI", "VEI", "EVI", "VVI", "EEE", "VVE") else NULL; z_eval_mat <- NULL
  if (requireNamespace("mclust", quietly = TRUE)) {
    set.seed(seed_i); gmm_fit <- tryCatch(if (exists("fit_parallel_mclust_gmm", mode = "function")) fit_parallel_mclust_gmm(X_core, seq_len(eff_k), modelNames) else mclust::Mclust(X_core, G = seq_len(eff_k), modelNames = modelNames, verbose = FALSE), error = function(e) NULL)
    if (!is.null(gmm_fit)) {
      bic_raw_mat <- as.matrix(gmm_fit$BIC); bic_vals <- apply(bic_raw_mat, 1, function(r) if (all(is.na(r))) NA_real_ else max(r, na.rm = TRUE))
      bic_table <- data.frame(K = seq_len(eff_k), BIC = round(bic_vals[seq_len(eff_k)], 2)); attr(bic_table, "k_entropies") <- attr(gmm_fit, "k_entropies")
      if (!is.null(colnames(bic_raw_mat))) for (mn in colnames(bic_raw_mat)) bic_table[[paste0("BIC_", mn)]] <- round(as.numeric(bic_raw_mat[seq_len(eff_k), mn]), 2)
      best_k <- gmm_fit$G; best_name <- gmm_fit$modelName; gmm_pred <- predict(gmm_fit, newdata = X_pcs); z_eval_mat <- as.matrix(gmm_pred$z)
      cls_sub <- as.integer(gmm_pred$classification); unc_sub <- if (!is.null(gmm_pred$uncertainty)) gmm_pred$uncertainty else 1.0 - apply(z_eval_mat, 1, max)
    }
  }
  if (is.null(bic_table)) { pure_res <- fit_gmm_em_pure(X_core, max_k = eff_k, X_eval = X_pcs, seed = seed_i); bic_table <- pure_res$bic_table; best_k <- pure_res$best$k; cls_sub <- pure_res$best$classification; unc_sub <- pure_res$best$uncertainty; z_eval_mat <- pure_res$best$z }
  raw_k <- as.integer(best_k); st_res <- if (exists("run_step04_student_t_consensus", mode = "function")) run_step04_student_t_consensus(X_core, max_k = eff_k, seed = seed_i) else NULL
  if (exists("apply_gmm_icl_bootstrap_gate", mode = "function") && !is.null(bic_table)) {
    icl_g <- apply_gmm_icl_bootstrap_gate(X_core, X_pcs, bic_table, best_k, best_name, cls_sub, unc_sub, modelNames = modelNames, pure_res = pure_res, is_intra_gmm = is_intra_gmm, seed = seed_i, z_eval_mat = z_eval_mat, student_t_res = st_res, coords_df = sub_v[core_idx, , drop = FALSE])
    bic_table <- icl_g$bic_table; best_k <- icl_g$best_k; best_name <- icl_g$best_name; cls_sub <- icl_g$cls_sub; unc_sub <- icl_g$unc_sub; did_icl_collapse <- isTRUE(icl_g$did_icl_collapse); msr_boot_p <- if (!is.null(icl_g$msr_boot_p)) as.numeric(icl_g$msr_boot_p) else NA_real_
    if (!is.null(icl_g$z_eval_mat)) z_eval_mat <- icl_g$z_eval_mat
  }
  if (!did_icl_collapse && best_k >= 2L && !is.null(z_eval_mat) && ncol(z_eval_mat) >= 2L && exists("merge_plastic_gmm_components_ridgeline", mode = "function")) {
    mrg <- merge_plastic_gmm_components_ridgeline(X_pcs, X_core, z_eval_mat, z_eval_mat[core_idx, , drop = FALSE], intraspecific_mode = is_intra_gmm, ridge_intraspecific_max = cfg_v2$ridge_intraspecific_max)
    if (isTRUE(mrg$merged_any)) { did_merge <- TRUE; message(sprintf("[Plasticity Gate] Morphological ridgeline unimodality test merged GMM K=%d -> K=%d.", best_k, mrg$best_k)); best_k <- mrg$best_k; cls_sub <- mrg$classification; unc_sub <- mrg$uncertainty; best_name <- paste0(best_name, "_RidgelineMerged") }
  }
  if (is_intra_gmm && best_k >= 2L && !is.null(cls_sub) && all(c("decimalLatitude", "decimalLongitude") %in% names(sub_v))) {
    la_i <- suppressWarnings(as.numeric(sub_v$decimalLatitude)); lo_i <- suppressWarnings(as.numeric(sub_v$decimalLongitude))
    qc_i <- if ("is_centroid_or_inst_coord" %in% names(sub_v)) tolower(trimws(as.character(sub_v$is_centroid_or_inst_coord))) %in% c("1", "1.0", "true", "t", "yes") else rep(FALSE, nrow(sub_v))
    go_i <- is.finite(la_i) & is.finite(lo_i) & !qc_i; dm_i <- ifelse(go_i, paste0(floor(la_i / 0.135), "_", floor(lo_i / 0.165)), NA_character_)
    if (sum(go_i, na.rm = TRUE) >= 6L && any(vapply(sort(unique(stats::na.omit(cls_sub))), function(ki) length(unique(stats::na.omit(dm_i[!is.na(cls_sub) & cls_sub == ki]))) < 2L, logical(1)))) { did_merge <- TRUE; best_k <- 1L; cls_sub <- rep(1L, nrow(X_pcs)); unc_sub <- rep(0.0, nrow(X_pcs)); best_name <- paste0(best_name, "_SingleDemeCollapsed") }
  }
  if (is_intra_gmm && best_k >= 2L && !is.null(cls_sub) && exists("enforce_native_gmm_cluster_floor_r", mode = "function")) { nf_g <- enforce_native_gmm_cluster_floor_r(sub_v, X_pcs, cls_sub, unc_sub, z_eval_mat, best_k, best_name); if (isTRUE(nf_g$merged_any)) { did_merge <- TRUE; best_k <- nf_g$best_k; cls_sub <- nf_g$cls_sub; unc_sub <- nf_g$unc_sub; best_name <- nf_g$best_name } }
  if (is.null(cls_sub)) { best_k <- 1L; best_name <- "Unimodal_G1_Null"; cls_sub <- rep(1L, nrow(X_pcs)); unc_sub <- rep(0.0, nrow(X_pcs)) }
  relab <- .canonical_relabel_gmm_clusters(sub_v, cls_sub, best_k, ref_cand, core_idx); cls_sub <- relab$cls_sub; cls <- rep(NA_integer_, nrow(df)); unc <- rep(NA_real_, nrow(df)); cls[valid_rows] <- cls_sub; unc[valid_rows] <- unc_sub
  bic_table <- .finalize_gmm_bic_table(bic_table, raw_k, best_k, best_name, nrow(X_core), relab$n_eff_ratio, ncol(X_pcs), bic_raw_mat, did_merge, did_icl_collapse)
  list(classification = cls, uncertainty = unc, best_k = best_k, model_name = best_name, selected_features = selected_cols, bic_table = bic_table, student_t_gmm_k = if (!is.null(st_res)) st_res$student_t_gmm_k else NA_integer_, student_t_2dbic = if (!is.null(st_res)) st_res$student_t_2dbic else NA_real_, morph_stream_b_selected_vars = stream_b_vars, morph_stream_b_msr_boot_p = msr_boot_p)
}

# 4. Canonical Discriminant Analysis with Passive Sample Projection
run_canonical_discriminant_analysis <- function(df, feature_cols, target_taxa, gmm_res = NULL, intraspecific_mode = FALSE) {
  message("Configuring Weighted Ledoit-Wolf Shrinkage CDA (Tier_0_Type_Anchor / Tier_1_Gold / Tier_2_Silver / Promoted_Bronze vs. passive projection)...")
  feature_cols <- intersect(as.character(feature_cols), names(df)); df$authority_weight <- compute_authority_precision_weights(df); authority_weight <- df$authority_weight
  is_basal_primary <- .basal_primary_mask(df); non_nov_c <- .is_non_novel_s04(df); is_reass_c <- if (exists(".is_reassigned_passive_mask", mode = "function")) .is_reassigned_passive_mask(df) else rep(FALSE, nrow(df)); is_intra <- isTRUE(intraspecific_mode) || (length(unique(stats::na.omit(df$species_standardized[non_nov_c]))) < 2)
  pc_req <- grep("^PC[0-9]+$", feature_cols, value = TRUE); non_pc_f <- setdiff(feature_cols, pc_req)
  has_pcs_only <- complete.cases(df[, if (length(pc_req) > 0) pc_req else feature_cols, drop = FALSE])
  has_pcs <- has_pcs_only | (if (length(non_pc_f) >= 2L) rowSums(is.finite(as.matrix(df[, non_pc_f, drop = FALSE]))) >= 2L else rep(FALSE, nrow(df)))
  screened_by_adaptive_anchors <- FALSE; df$is_confident_label_noise <- rep(FALSE, nrow(df))
  if (is_intra) {
    cl_u <- if (!is.null(gmm_res) && !is.null(gmm_res$classification)) as.integer(gmm_res$classification) else rep(1L, nrow(df)); cl_u[has_pcs & is.na(cl_u)] <- 1L
    df$grouping_col <- ifelse(is.na(cl_u), NA_character_, paste0("Morphotype_K", cl_u)); min_grp_k <- min(2L, max(1L, length(unique(stats::na.omit(cl_u[has_pcs])))))
    is_active <- (df$authority_weight > 0) & !is_reass_c & is_basal_primary & non_nov_c & !is.na(df$grouping_col) & has_pcs
    if (sum(table(df$grouping_col[is_active]) >= 2L) < min_grp_k) is_active <- !is_reass_c & is_basal_primary & non_nov_c & !is.na(df$grouping_col) & has_pcs
    if (sum(table(df$grouping_col[is_active]) >= 2L) < min_grp_k) is_active <- !is_reass_c & non_nov_c & !is.na(df$grouping_col) & has_pcs
    act_tab <- table(df$grouping_col[is_active]); target_taxa <- sort(names(act_tab[act_tab >= 2L])); if (length(target_taxa) < min_grp_k) target_taxa <- sort(unique(stats::na.omit(df$grouping_col[is_active])))
    is_active <- is_active & (df$grouping_col %in% target_taxa); is_train_cand <- is_active
    df$authority_weight <- compute_authority_precision_weights(df, active_mask = is_active); authority_weight <- df$authority_weight
  } else {
    df$grouping_col <- df$species_standardized; used_unscreened_fb <- FALSE
    anc_cda <- select_adaptive_reference_anchors(df, feature_matrix = as.matrix(df[, feature_cols, drop = FALSE]), taxon_col = "grouping_col")
    df$is_promoted_bronze <- anc_cda$is_promoted_bronze; df$anchor_tier_source <- anc_cda$anchor_tier_source; df$is_confident_label_noise <- as.logical(anc_cda$is_confident_label_noise); df$anchor_student_t_weight <- if (!is.null(anc_cda$anchor_student_t_weight)) anc_cda$anchor_student_t_weight else rep(1.0, nrow(df))
    df$authority_weight <- compute_authority_precision_weights(df, active_mask = anc_cda$active_mask); authority_weight <- df$authority_weight
    is_train_cand <- anc_cda$active_mask & !is_reass_c & is_basal_primary & (df$grouping_col %in% target_taxa) & has_pcs; tr_tab <- table(factor(df$grouping_col[is_train_cand], levels = target_taxa))
    if (sum(tr_tab >= 2L) >= 2L) { target_taxa <- names(tr_tab[tr_tab >= 2L]); is_train_cand <- is_train_cand & (df$grouping_col %in% target_taxa) } else if (any(tr_tab < 2L)) {
      if (length(unique(df$grouping_col[is_train_cand])) >= 2L) target_taxa <- intersect(target_taxa, unique(df$grouping_col[is_train_cand]))
      fb_c <- anc_cda$active_mask & !is_reass_c & (df$species_standardized %in% target_taxa) & has_pcs
      if (all(table(factor(df$grouping_col[fb_c], levels = target_taxa)) >= 2L)) is_train_cand <- fb_c else { is_train_cand <- !is_reass_c & (df$grouping_col %in% target_taxa) & has_pcs; used_unscreened_fb <- TRUE }
    }
    screened_by_adaptive_anchors <- (!used_unscreened_fb) && (sum(is_train_cand) >= 5L); is_active <- is_train_cand
  }
  keep_cda_comp <- vapply(feature_cols, function(fc) ((fc %in% pc_req) && any(is.finite(suppressWarnings(as.numeric(df[[fc]][is_train_cand]))))) || (mean(is.finite(suppressWarnings(as.numeric(df[[fc]][is_train_cand])))) >= 0.70), logical(1))
  if (sum(keep_cda_comp) >= 2L) feature_cols <- feature_cols[keep_cda_comp]
  X_raw_cand <- as.matrix(df[, feature_cols, drop = FALSE]); storage.mode(X_raw_cand) <- "double"
  X_full <- if (exists("impute_step04_zero_size_fabrication_r", mode = "function")) impute_step04_zero_size_fabrication_r(X_raw_cand, df, ref_mask = is_train_cand, group_vec = df$grouping_col) else if (exists("impute_matrix_iterative_pca_r", mode = "function")) impute_matrix_iterative_pca_r(X_raw_cand, ref_mask = is_train_cand) else X_raw_cand
  for (j in seq_len(ncol(X_full))) { na_tr <- is_train_cand & is.na(X_full[, j]); if (any(na_tr)) X_full[na_tr, j] <- if (any(!is.na(X_full[is_train_cand, j]))) stats::median(X_full[is_train_cand, j], na.rm = TRUE) else 0.0 }
  if (!is.null(attr(df, "raw_pc_variances"))) attr(X_full, "raw_pc_variances") <- attr(df, "raw_pc_variances")
  X_c_sel <- X_full[is_train_cand, , drop = FALSE]; if (!is.null(attr(df, "raw_pc_variances"))) attr(X_c_sel, "raw_pc_variances") <- attr(df, "raw_pc_variances")
  feature_cols <- select_morphometric_subspace(X_c_sel, group_vec = df$grouping_col[is_train_cand], aux_df = df[is_train_cand, , drop = FALSE], allow_supervised_f = !is_intra)
  if (any(!has_pcs_only[has_pcs])) { ect_cda <- grep("^ECT_PC[0-9]+(_std)?$", colnames(X_full), value = TRUE); if (length(ect_cda) > 0L) feature_cols <- unique(c(feature_cols, ect_cda[seq_len(min(3L, length(ect_cda)))])) }
  X <- X_full[, feature_cols, drop = FALSE]; p <- ncol(X)
  if (!screened_by_adaptive_anchors) {
    for (grp in target_taxa) {
      cand_k <- which(is_train_cand & df$grouping_col == grp); n_k <- length(cand_k)
      if (n_k >= 5) {
        sub_x <- X[cand_k, , drop = FALSE]; d2_k <- tryCatch(stats::mahalanobis(sub_x, colMeans(sub_x), stats::cov(sub_x) + diag(1e-4, p)), error = function(e) rep(0, n_k))
        drop_k <- !is.na(d2_k) & (d2_k > stats::qchisq(0.95, df = p)); drop_k[.identify_type_specimen_vec(df[cand_k, , drop = FALSE])$is_type_specimen] <- FALSE
        if (sum(!drop_k) >= 2) is_train_cand[cand_k[drop_k]] <- FALSE
      }
    }
  }
  if (!is_intra) is_active <- is_train_cand
  df$authority_weight <- compute_authority_precision_weights(df, active_mask = is_active); authority_weight <- df$authority_weight
  df$spatial_balance_weight <- compute_spatial_balance_weights(df, active_mask = is_train_cand, recompute = TRUE)
  st_w_all <- if ("anchor_student_t_weight" %in% names(df)) suppressWarnings(as.numeric(df$anchor_student_t_weight)) else rep(1.0, nrow(df)); st_w_all[!is.finite(st_w_all) | st_w_all <= 0] <- 1.0
  eff_weight <- authority_weight * df$spatial_balance_weight * st_w_all; active_idx <- which(is_train_cand); passive_idx <- which(!is_active)
  message(sprintf("Active Anchors (Complete): %d | Passive Projected: %d", length(active_idx), length(passive_idx)))
  if (length(active_idx) < length(target_taxa)) stop("Insufficient complete active reference anchors for CDA.")
  if (exists("scale_step04_cda_blocks_r", mode = "function")) X <- scale_step04_cda_blocks_r(X, active_idx)
  X_a <- X[active_idx, , drop = FALSE]; y_a <- df$grouping_col[active_idx]; eff_weight <- eff_weight[active_idx]; if (all(eff_weight <= 0)) eff_weight <- rep(1.0, length(active_idx))
  if (!is_intra && length(target_taxa) >= 2L && exists(".balance_cda_class_weights", mode = "function")) eff_weight <- .balance_cda_class_weights(y_a, eff_weight, target_taxa)
  w_a <- eff_weight; N_a <- nrow(X_a)
  grp_factor <- droplevels(factor(y_a)); cda_cv_fm <- if (exists("compute_weighted_shrinkage_cda_loocv", mode = "function")) names(formals(compute_weighted_shrinkage_cda_loocv)) else character(0)
  loocv_accuracy <- if (is_intra && all(grepl("^Morphotype_K", levels(grp_factor)))) NA_real_ else tryCatch({
    if ("allow_supervised_f" %in% cda_cv_fm && "trim_fold_outliers" %in% cda_cv_fm) {
      compute_weighted_shrinkage_cda_loocv(X_a, grp_factor, w_a, coords_df = df[active_idx, , drop = FALSE], X_cand = X_raw_cand[active_idx, , drop = FALSE], allow_supervised_f = !is_intra, trim_fold_outliers = !screened_by_adaptive_anchors)
    } else compute_weighted_shrinkage_cda_loocv(X_a, grp_factor, w_a, coords_df = df[active_idx, , drop = FALSE], X_cand = X_raw_cand[active_idx, , drop = FALSE])
  }, error = function(e) NA_real_)
  message(sprintf("CDA Gathering/Deme-Blocked Morphological CV Accuracy (loocv_accuracy): %s", ifelse(is.na(loocv_accuracy), "NA (post-clustering descriptive ordination)", sprintf("%.4f", loocv_accuracy))))
  g_levels <- target_taxa; g <- length(g_levels); grand_mean <- colSums(X_a * w_a) / sum(w_a)
  if (g == 1L) {
    Xc1 <- sweep(X_a, 2L, grand_mean, "-"); S_reg1 <- compute_ledoit_wolf_cov(crossprod(Xc1 * sqrt(w_a)) / max(sum(w_a) - 1.0, 1.0), X_centered = Xc1, n_obs = N_a, weights = w_a); eig1 <- eigen(S_reg1, symmetric = TRUE)
    Xp1 <- X; for (ci in seq_len(p)) if (any(is.na(Xp1[, ci]))) Xp1[is.na(Xp1[, ci]), ci] <- grand_mean[ci]
    Z1 <- sweep(Xp1, 2L, grand_mean, "-") %*% eig1$vectors[, seq_len(min(3L, p)), drop = FALSE]; while (ncol(Z1) < 3L) Z1 <- cbind(Z1, 0.0); colnames(Z1) <- c("Can1", "Can2", "Can3")
    vp1 <- round(100.0 * pmax(eig1$values, 0) / max(sum(pmax(eig1$values, 0)), 1e-12), 2); sc1 <- suppressWarnings(stats::cor(X_a, Z1[active_idx, 1:2, drop = FALSE])); sc1[!is.finite(sc1)] <- 0.0
    cm1 <- matrix(0.0, nrow = 1L, ncol = 3L, dimnames = list(g_levels, colnames(Z1))); pp1 <- matrix(1.0, nrow = nrow(df), ncol = 1L, dimnames = list(NULL, g_levels))
    Si1 <- tryCatch(solve(S_reg1), error = function(e) diag(1.0 / pmax(diag(S_reg1), 1e-5), nrow = p, ncol = p)); d1 <- sweep(Xp1, 2L, grand_mean, "-")
    sd1 <- round(pmax(0.0, rowSums((d1 %*% Si1) * d1)) / (1.0 + 1.0 / max(1.0, (sum(w_a)^2) / max(sum(w_a^2), 1e-12))), 4)
    return(list(eigenvalues = pmax(eig1$values, 0), variance_pct = vp1, canonical_scores = Z1, centroids = cm1, canonical_scores_full = Z1[, 1, drop = FALSE], centroids_full = cm1[, 1, drop = FALSE], num_canonical_axes = 1L,
                shrinkage_lambda = attr(S_reg1, "shrinkage_lambda"), selected_features = feature_cols, predicted_taxon = rep(g_levels[1L], nrow(df)), posterior_prob = rep(1.0, nrow(df)), second_taxon = rep(NA_character_, nrow(df)),
                second_posterior_prob = rep(0.0, nrow(df)), post_probs = pp1, posterior_margin = rep(1.0, nrow(df)), is_active = is_active, is_promoted_bronze = df$is_promoted_bronze, is_confident_label_noise = df$is_confident_label_noise,
                anchor_tier_source = df$anchor_tier_source, authority_weight = df$authority_weight, structure_loadings = sc1, loocv_accuracy = loocv_accuracy, grouping_col = df$grouping_col, X_proj = Xp1, S_reg = S_reg1,
                self_morph_mahal_d2 = sd1, self_morph_df = rep(as.integer(p), nrow(df)), oof_posterior_prob = rep(1.0, nrow(df)), cl_target_threshold = rep(NA_real_, nrow(df)), is_intraspecific_mode = is_intra))
  }
  B <- matrix(0, p, p); W <- matrix(0, p, p); X_centered <- matrix(0, N_a, p, dimnames = dimnames(X_a)); group_means <- matrix(0, g, p, dimnames = list(g_levels, feature_cols))
  for (k in seq_along(g_levels)) {
    km <- (y_a == g_levels[k]); sx <- X_a[km, , drop = FALSE]; wk <- eff_weight[km]
    if (nrow(sx) > 0) { mk <- colSums(sx * wk) / sum(wk); group_means[k, ] <- mk; dm <- mk - grand_mean; B <- B + sum(wk) * (dm %*% t(dm)); dx <- t(t(sx) - mk); W <- W + (t(dx) %*% (dx * wk)); X_centered[km, ] <- dx }
  }
  denom_w <- max(sum(w_a) - sum(vapply(g_levels, function(gk) { wk <- w_a[y_a == gk]; if (sum(wk) > 0) sum(wk^2) / sum(wk) else 1.0 }, numeric(1))), 1.0)
  S_reg <- compute_ledoit_wolf_cov(W / denom_w, X_centered = X_centered, n_obs = N_a, weights = w_a); k_full <- max(1L, min(p, g - 1L))
  eig_cda <- solve_shrinkage_cda_eigen(S_reg, B, max_axes = k_full); eig_vals <- eig_cda$values; eig_vecs_full <- eig_cda$vectors; var_pct <- round((eig_vals / max(sum(eig_vals), 1e-12)) * 100, 2)
  message(sprintf("=== CDA Canonical Variates (K_full = %d, Ledoit-Wolf lambda = %.5f) ===", k_full, attr(S_reg, "shrinkage_lambda")))
  for (j in seq_len(k_full)) message(sprintf("  Can%d: Eigenvalue = %7.4f (%5.2f%% variation)", j, eig_vals[j], var_pct[j]))
  Z_anchors_full <- sweep(X_a, 2L, grand_mean, "-") %*% eig_vecs_full; struct_corr <- suppressWarnings(stats::cor(X_a, Z_anchors_full)); struct_corr[!is.finite(struct_corr)] <- 0.0
  X_proj <- X; for (ci in seq_len(p)) { na_m <- is.na(X_proj[, ci]); if (any(na_m)) X_proj[na_m, ci] <- grand_mean[ci] }
  Z_all_full <- sweep(X_proj, 2L, grand_mean, "-") %*% eig_vecs_full; centroids_full <- sweep(group_means, 2L, grand_mean, "-") %*% eig_vecs_full
  colnames(Z_all_full) <- colnames(Z_anchors_full) <- colnames(centroids_full) <- paste0("Can", seq_len(k_full)); rownames(centroids_full) <- g_levels
  alpha_pr <- if (identical(trimws(Sys.getenv("PLANTMATICS_STAGE2_UNIFORM_PRIOR", unset = "")), "1")) 0.0 else if (!is_intra && exists("load_step04_v2_config", mode = "function")) load_step04_v2_config()$cda_prior_tempering_alpha else 0.0; priors <- if (is.finite(alpha_pr) && alpha_pr > 0.0) { nk_p <- vapply(g_levels, function(gk) max(1.0, as.numeric(sum(y_a == gk))), numeric(1L)); pr <- nk_p^alpha_pr; pr / sum(pr) } else rep(1/g, g); post_probs <- matrix(0.0, nrow = nrow(df), ncol = g, dimnames = list(NULL, g_levels))
  for (k in seq_along(g_levels)) { dz <- sweep(Z_all_full, 2L, centroids_full[k, ], "-"); post_probs[, k] <- log(priors[k]) - 0.5 * rowSums(dz^2) }
  pp_fin <- ifelse(is.finite(post_probs), post_probs, -Inf); post_probs <- exp(post_probs - pp_fin[cbind(seq_len(nrow(post_probs)), max.col(pp_fin, ties.method = "first"))]); post_probs <- post_probs / pmax(rowSums(post_probs, na.rm = TRUE), 1e-12)
  if (exists("project_uncalibrated_cda_subspace_r", mode = "function")) {
    pu <- project_uncalibrated_cda_subspace_r(df, X, grand_mean, group_means, S_reg, priors, Z_all_full, post_probs); post_probs <- pu$post_probs
    if (!is.null(dc <- attr(post_probs, "dx_uncal_cond"))) { X_proj[dc$rows, ] <- sweep(dc$dx, 2L, grand_mean, "+"); Z_all_full[dc$rows, ] <- dc$dx %*% eig_vecs_full }
  }
  pred_idx <- max.col(post_probs, ties.method = "first"); posterior_prob <- post_probs[cbind(seq_len(nrow(post_probs)), pred_idx)]
  second_idx <- if (g >= 2L) { pp2 <- post_probs; pp2[cbind(seq_len(nrow(pp2)), pred_idx)] <- -Inf; max.col(pp2, ties.method = "first") } else rep(NA_integer_, nrow(df))
  second_taxon <- if (g >= 2L) colnames(post_probs)[second_idx] else rep(NA_character_, nrow(df)); second_posterior_prob <- if (g >= 2L) post_probs[cbind(seq_len(nrow(post_probs)), second_idx)] else rep(0.0, nrow(df))
  posterior_margin <- posterior_prob - second_posterior_prob; num_ord <- min(3L, k_full); Z_all <- Z_all_full[, seq_len(num_ord), drop = FALSE]; canonical_centroids <- centroids_full[, seq_len(num_ord), drop = FALSE]
  orth_against <- function(vec, bm) { v <- as.numeric(vec) - mean(vec, na.rm = TRUE); for (bc in seq_len(ncol(bm))) { b <- as.numeric(bm[, bc]); v <- v - (sum(v * b, na.rm = TRUE) / max(sum(b^2, na.rm = TRUE), 1e-12)) * b }; v }
  if (ncol(Z_all) == 1L) { c2 <- orth_against(if ("PC1" %in% colnames(X_proj)) X_proj[, "PC1"] else X_proj[, 1], Z_all); if (stats::sd(c2, na.rm = TRUE) < 1e-8 && ncol(X_proj) >= 2) c2 <- orth_against(X_proj[, 2], Z_all); Z_all <- cbind(Z_all, c2) }
  if (ncol(Z_all) == 2L) { c3 <- orth_against(if ("PC3" %in% colnames(X_proj)) X_proj[, "PC3"] else if ("PC2" %in% colnames(X_proj)) X_proj[, "PC2"] else X_proj[, min(3L, ncol(X_proj))], Z_all); if (stats::sd(c3, na.rm = TRUE) < 1e-8 && ncol(X_proj) >= 2) c3 <- orth_against(X_proj[, 2], Z_all); Z_all <- cbind(Z_all, c3) }
  colnames(Z_all) <- paste0("Can", seq_len(ncol(Z_all)))
  if (ncol(canonical_centroids) < ncol(Z_all)) for (ec in (ncol(canonical_centroids) + 1L):ncol(Z_all)) canonical_centroids <- cbind(canonical_centroids, sapply(g_levels, function(grp) mean(Z_all[active_idx[y_a == grp], ec], na.rm = TRUE)))
  colnames(canonical_centroids) <- colnames(Z_all); rownames(canonical_centroids) <- g_levels
  oof_self <- if (exists(".compute_oof_cda_and_self_ellipsoid", mode = "function")) .compute_oof_cda_and_self_ellipsoid(X_proj = X_proj, active_idx = active_idx, y_a = y_a, w_a = w_a, g_levels = g_levels, group_means = group_means, S_reg = S_reg, grouping_col_all = df$grouping_col, predicted_taxon_all = g_levels[pred_idx], posterior_prob_all = posterior_prob, coords_df = df, intraspecific_mode = is_intra, Z_all_full = Z_all_full, centroids_full = centroids_full, post_probs = post_probs, X_cand = X_full, allow_supervised_f = !is_intra, X_raw_obs = X_raw_cand[, feature_cols, drop = FALSE]) else list(self_morph_mahal_d2 = rep(NA_real_, nrow(df)), self_morph_df = rep(as.integer(p), nrow(df)), self_morph_neff = rep(NA_real_, nrow(df)), neff_g = NULL, oof_posterior_prob = posterior_prob, cl_target_threshold = rep(NA_real_, nrow(df)), cl_class_map = NULL)
  list(eigenvalues = eig_vals, variance_pct = var_pct, canonical_scores = Z_all, centroids = canonical_centroids, canonical_scores_full = Z_all_full, centroids_full = centroids_full, num_canonical_axes = k_full,
       shrinkage_lambda = attr(S_reg, "shrinkage_lambda"), selected_features = feature_cols, predicted_taxon = g_levels[pred_idx], posterior_prob = posterior_prob, second_taxon = second_taxon,
       second_posterior_prob = second_posterior_prob, post_probs = post_probs, posterior_margin = posterior_margin, is_active = is_active, is_promoted_bronze = df$is_promoted_bronze, is_confident_label_noise = df$is_confident_label_noise,
       anchor_tier_source = df$anchor_tier_source, authority_weight = df$authority_weight, anchor_student_t_weight = st_w_all, structure_loadings = struct_corr, loocv_accuracy = loocv_accuracy, grouping_col = df$grouping_col, X_proj = X_proj, S_reg = S_reg, prior_alpha_passive = alpha_pr,
       self_morph_mahal_d2 = oof_self$self_morph_mahal_d2, self_morph_df = oof_self$self_morph_df, self_morph_neff = oof_self$self_morph_neff, neff_g = oof_self$neff_g, oof_fold_id = oof_self$oof_fold_id, oof_post_probs = oof_self$oof_post_probs, oof_posterior_prob = oof_self$oof_posterior_prob, cl_target_threshold = oof_self$cl_target_threshold, cl_class_map = oof_self$cl_class_map,
       given_taxon_prob = oof_self$given_taxon_prob, sympatric_best_taxon = oof_self$sympatric_best_taxon, sympatric_posterior_prob = oof_self$sympatric_posterior_prob, sympatric_bf_vs_given = oof_self$sympatric_bf_vs_given, target_congener_gold_d2 = oof_self$target_congener_gold_d2, target_congener_can_d2 = oof_self$target_congener_can_d2, D2_gold_mat = oof_self$D2_gold_mat, D2_can_mat = oof_self$D2_can_mat, is_intraspecific_mode = is_intra)
}

# 5. Outlier Flagging & Herbarium Misidentification Auditing
audit_misidentifications <- function(df, cda_res, gmm_res = NULL, selected_features = NULL) {
  message("Auditing specimens for morphospace outliers & label discordances...")
  n <- nrow(df); flags <- logical(n); triage <- character(n); reasons <- character(n); grp_vec <- if (!is.null(cda_res$grouping_col)) cda_res$grouping_col else df$species_standardized
  is_intra_audit <- length(unique(stats::na.omit(df$species_standardized))) < 2 || any(grepl("^Morphotype_K", grp_vec))
  sel_feats <- intersect(as.character(unique(c(selected_features, cda_res$selected_features, gmm_res$selected_features))), names(df))
  if (length(sel_feats) == 0L) sel_feats <- discover_sorted_morph_cols(df, "^PC[0-9]+$")
  pc_c <- sel_feats[vapply(sel_feats, function(fc) is.numeric(df[[fc]]) && sum(is.finite(df[[fc]])) >= 10L, logical(1))]; if (length(pc_c) < 2L) pc_c <- discover_sorted_morph_cols(df, "^PC[0-9]+$")
  mahal_out <- if (is_intra_audit && length(pc_c) >= 2 && nrow(df) >= 10) {
    Xm <- as.matrix(df[, pc_c, drop = FALSE]); act_m <- which(as.logical(cda_res$is_active)); if (length(act_m) < 5L) act_m <- seq_len(n)
    for (jc in seq_len(ncol(Xm))) Xm[!is.finite(Xm[, jc]), jc] <- stats::median(Xm[act_m, jc], na.rm = TRUE)
    rob_f <- if (exists(".fit_fast_mcd_cov", mode = "function")) .fit_fast_mcd_cov(Xm[act_m, , drop = FALSE]) else NULL
    mu_m <- if (!is.null(rob_f)) rob_f$center else apply(Xm[act_m, , drop = FALSE], 2, stats::median, na.rm = TRUE); S_m <- if (!is.null(rob_f)) (rob_f$cov + diag(1e-5, ncol(Xm))) else (stats::cov(Xm[act_m, , drop = FALSE]) + diag(1e-5, ncol(Xm)))
    obs_fr <- rowMeans(is.finite(as.matrix(df[, pc_c, drop = FALSE])))
    d2 <- tryCatch(stats::mahalanobis(Xm, mu_m, S_m), error = function(e) rep(0, n)); out_m <- !is.na(d2) & (((d2 > stats::qchisq(0.975, df = ncol(Xm))) & (obs_fr >= 1.0)) | ((d2 > stats::qchisq(0.999999, df = ncol(Xm))) & (obs_fr >= 0.50)))
    out_m[.identify_type_specimen_vec(df)$is_type_specimen] <- FALSE; out_m
  } else rep(FALSE, n)
  for (i in seq_len(n)) {
    raw_sp <- as.character(grp_vec[i]); if (is.na(raw_sp) || !nzchar(raw_sp)) raw_sp <- as.character(df$species_standardized[i])
    ar_i <- .format_step04_anchor_audit_reason(i, df, cda_res, raw_sp, as.character(cda_res$predicted_taxon[i]), cda_res$posterior_prob[i], isTRUE(cda_res$is_active[i]))
    flags[i] <- ar_i$flag; triage[i] <- ar_i$triage; reasons[i] <- ar_i$reason
    if (is_intra_audit && !flags[i] && isTRUE(mahal_out[i])) { flags[i] <- TRUE; triage[i] <- "HIGH"; reasons[i] <- "Intraspecific_Mahalanobis_Morphospace_Outlier" }
  }
  tc <- compute_type_specimen_morph_control(df, cda_res$X_proj, cda_res$S_reg, cda_res, gmm_res, flags = flags, triage = triage, reasons = reasons); flags <- tc$flags; triage <- tc$triage; reasons <- tc$reasons
  for (cn in c("type_status", "is_type_specimen", "has_empirical_type_anchor", "type_morph_mahal_d2", "nearest_type_morph_taxon", "nearest_type_basionym", "nearest_type_basionym_d2", "type_morph_concordance", "is_typical_morphotype", "min_congener_mahal_d2", "min_congener_taxon", "open_set_novelty_p", "open_set_df", "conformal_prediction_set")) df[[cn]] <- tc[[cn]]
  df$self_morph_mahal_d2 <- if (!is.null(cda_res$self_morph_mahal_d2)) as.numeric(cda_res$self_morph_mahal_d2) else rep(NA_real_, n)
  df$self_morph_df <- if (!is.null(cda_res$self_morph_df)) as.integer(cda_res$self_morph_df) else rep(NA_integer_, n)
  df$cda_oof_posterior_prob <- if (!is.null(cda_res$oof_posterior_prob)) round(as.numeric(cda_res$oof_posterior_prob), 4) else rep(NA_real_, n)
  df$cl_target_threshold <- if (!is.null(cda_res$cl_target_threshold)) round(as.numeric(cda_res$cl_target_threshold), 4) else rep(NA_real_, n)
  df$cda_given_taxon_prob <- if (!is.null(cda_res$given_taxon_prob)) as.numeric(cda_res$given_taxon_prob) else rep(NA_real_, n)
  df$cda_sympatric_best_taxon <- if (!is.null(cda_res$sympatric_best_taxon)) as.character(cda_res$sympatric_best_taxon) else rep(NA_character_, n)
  df$cda_sympatric_posterior_prob <- if (!is.null(cda_res$sympatric_posterior_prob)) as.numeric(cda_res$sympatric_posterior_prob) else rep(NA_real_, n); df$cda_sympatric_bf_vs_given <- if (!is.null(cda_res$sympatric_bf_vs_given)) as.numeric(cda_res$sympatric_bf_vs_given) else rep(NA_real_, n); df$target_congener_gold_d2 <- if (!is.null(cda_res$target_congener_gold_d2)) as.numeric(cda_res$target_congener_gold_d2) else rep(NA_real_, n)
  if (exists("attach_step04_misid_capture_cols_r", mode = "function")) df <- attach_step04_misid_capture_cols_r(df, cda_res)
  p_audit <- max(2L, if (!is.null(cda_res$X_proj)) ncol(cda_res$X_proj) else length(pc_c))
  type_df_audit <- if (!is.null(tc$type_morph_df) && length(tc$type_morph_df) == n) pmax(1L, as.integer(tc$type_morph_df)) else rep(p_audit, n)
  self_df_audit <- ifelse(!is.na(df$self_morph_df) & df$self_morph_df >= 1L, as.integer(df$self_morph_df), p_audit)
  osr_df_audit <- ifelse(!is.na(df$open_set_df) & df$open_set_df >= 1L, as.integer(df$open_set_df), p_audit)
  z_type <- chisq_wilson_hilferty_z_r(df$type_morph_mahal_d2, type_df_audit); z_self <- chisq_wilson_hilferty_z_r(df$self_morph_mahal_d2, self_df_audit); z_cong <- chisq_wilson_hilferty_z_r(df$min_congener_mahal_d2, osr_df_audit)
  df$type_morph_z <- round(z_type, 4); df$self_morph_z <- round(z_self, 4); df$min_congener_z <- round(z_cong, 4)
  z95_cong <- chisq_wilson_hilferty_z_r(stats::qchisq(0.95, df = osr_df_audit), osr_df_audit); z99_type <- chisq_wilson_hilferty_z_r(stats::qchisq(0.99, df = type_df_audit), type_df_audit); z995_type <- chisq_wilson_hilferty_z_r(stats::qchisq(0.995, df = type_df_audit), type_df_audit)
  is_type_audit <- as.logical(df$is_type_specimen); is_type_audit[is.na(is_type_audit)] <- FALSE; is_osr_novel <- !is.na(df$open_set_novelty_p) & (df$open_set_novelty_p < 0.01)
  cauline_high_conf <- !("morph_tier_source" %in% names(df)) | is.na(df$morph_tier_source) | !(as.character(df$morph_tier_source) %in% c("Cauline_Only_Fallback", "Transitional_Passive")) | (!is.na(cda_res$posterior_prob) & cda_res$posterior_prob >= 0.85) | (!is.na(df$cda_sympatric_bf_vs_given) & df$cda_sympatric_bf_vs_given >= 25.0)
  intra_z_misid <- is_intra_audit & is.finite(z_cong) & is.finite(z_type) & (z_cong < z95_cong) & (z_type > z99_type) & (z_cong < ifelse(is.finite(z_self), pmin(z_type, z_self), z_type))
  misid_flags <- !is_type_audit & cauline_high_conf & ((!is_intra_audit & flags & !is_osr_novel) | intra_z_misid)
  if (exists("apply_open_or_hybrid_concept_audit_overrides", mode = "function")) {
    oh_ov <- apply_open_or_hybrid_concept_audit_overrides(df, cda_res, flags, triage, reasons, misid_flags, p_audit)
    cda_res <- oh_ov$cda_res; flags <- oh_ov$flags; triage <- oh_ov$triage; reasons <- oh_ov$reasons; misid_flags <- oh_ov$misid_flags
  }
  mis_sync <- which(misid_flags & (triage %in% c("CLEAN", "LOW"))); if (length(mis_sync) > 0L) { triage[mis_sync] <- "HIGH"; reasons[mis_sync] <- ifelse(!is.na(df$min_congener_taxon[mis_sync]), sprintf("Intraspecific_Congener_OSR_Misidentification_to_%s", gsub(" ", "_", df$min_congener_taxon[mis_sync])), "Intraspecific_Congener_OSR_Misidentification") }
  is_co_out <- if ("is_contour_outlier" %in% names(df)) (!is.na(df$is_contour_outlier) & as.logical(df$is_contour_outlier)) else rep(FALSE, n)
  is_gross_out <- (is_co_out & is.finite(z_self) & z_self > 6.0) | (!is.na(df$conformal_prediction_set) & toupper(trimws(as.character(df$conformal_prediction_set))) == "NONE" & is.finite(z_self) & z_self > 10.0)
  outlier_flags <- !is_type_audit & (is_osr_novel | mahal_out | is_gross_out | (is.finite(z_type) & (z_type > z995_type) & !misid_flags))
  nov_idx <- which(outlier_flags & !misid_flags & (triage %in% c("CLEAN", "LOW"))); if (length(nov_idx) > 0L) { triage[nov_idx] <- "HIGH"; reasons[nov_idx] <- "Open_Set_Morphospace_Outlier_Novelty" }
  if (!is.null(cda_res$is_promoted_bronze)) df$is_promoted_bronze <- as.logical(cda_res$is_promoted_bronze)
  df$is_confident_label_noise <- if (!is.null(cda_res$is_confident_label_noise)) as.logical(cda_res$is_confident_label_noise) else rep(FALSE, n)
  if (!is.null(cda_res$anchor_tier_source)) df$anchor_tier_source <- cda_res$anchor_tier_source
  df$authority_weight <- if (!is.null(cda_res$authority_weight)) cda_res$authority_weight else compute_authority_precision_weights(df)
  if (!is.null(gmm_res$classification)) df$gmm_cluster <- gmm_res$classification; if (!is.null(gmm_res$uncertainty)) df$gmm_uncertainty <- round(gmm_res$uncertainty, 4)
  df$loocv_accuracy <- cda_res$loocv_accuracy; df$selected_morph_features <- paste(sel_feats, collapse = ";"); df$cda_predicted_taxon <- cda_res$predicted_taxon; df$cda_posterior_prob <- round(cda_res$posterior_prob, 4)
  df$cda_second_taxon <- if (!is.null(cda_res$second_taxon)) as.character(cda_res$second_taxon) else NA_character_; df$cda_second_posterior_prob <- round(cda_res$second_posterior_prob, 4); df$cda_posterior_margin <- round(cda_res$posterior_margin, 4)
  df$can1 <- round(cda_res$canonical_scores[, 1], 5); df$can2 <- if (ncol(cda_res$canonical_scores) >= 2) round(cda_res$canonical_scores[, 2], 5) else 0.0; df$can3 <- if (ncol(cda_res$canonical_scores) >= 3) round(cda_res$canonical_scores[, 3], 5) else 0.0
  df$is_passive <- !cda_res$is_active; df$morphometric_outlier_flag <- as.logical(outlier_flags); df$misidentification_flag <- as.logical(misid_flags); df$triage_priority <- triage; df$discordance_reason <- reasons
  if (exists("enforce_multiramet_sheet_consistency_r", mode = "function")) df <- enforce_multiramet_sheet_consistency_r(df, cda_res, gmm_res)
  if ("AR_inv" %in% names(df)) df$reproductive_trait_status <- ifelse(is.na(df$AR_inv), "Unexpanded_or_Absent", "Measured")
  message(sprintf("Audit Complete: %d morphospace outliers/discordances flagged (%d HIGH, %d MEDIUM)", sum(flags), sum(triage == "HIGH"), sum(triage == "MEDIUM"))); df
}

# 6. Main Workflow Orchestrator
.read_csv_s04 <- function(p) if (requireNamespace("data.table", quietly = TRUE) && isTRUE(file.info(p)$size > 1048576)) as.data.frame(data.table::fread(p, data.table = FALSE, showProgress = FALSE)) else read.csv(p, stringsAsFactors = FALSE)

run_gmm_morphotools_pipeline <- function(opts) {
  mp <- if (!is.null(opts$morph_plan) && nzchar(trimws(opts$morph_plan))) trimws(opts$morph_plan) else trimws(Sys.getenv("PLANTMATICS_MORPH_PLAN", unset = ""))
  if (nzchar(mp) && file.exists(mp) && isTRUE(.src_s04("morphometrics/gmm_cda/step04_selective_dispatch.R", "run_step04_selective_pipeline_r"))) return(run_step04_selective_pipeline_r(mp, opts, stage_dir = opts$morph_stage_dir))
  cfg_s04 <- if (exists("load_step04_morphometrics_config", mode = "function")) load_step04_morphometrics_config() else list(allometry_r2_threshold = 0.10)
  vouchers_df <- if (file.exists(opts$vouchers)) .read_csv_s04(opts$vouchers) else NULL
  db_efa <- if (exists("fetch_step04_morphometrics_from_db", mode = "function")) fetch_step04_morphometrics_from_db(opts$vouchers, opts$harmonics, active_catalogs = if (!is.null(vouchers_df) && "catalogNumber" %in% names(vouchers_df)) vouchers_df$catalogNumber else NULL) else NULL
  if (!is.null(db_efa) && nrow(db_efa) > 0L) {
    na_dyn <- grep("^PC[0-9]+$|^[ABCD][0-9]+$", names(db_efa), value = TRUE)
    drop_na <- na_dyn[vapply(na_dyn, function(cl) !any(is.finite(suppressWarnings(as.numeric(db_efa[[cl]])))), logical(1))]
    if (length(drop_na) > 0L) db_efa <- db_efa[, setdiff(names(db_efa), drop_na), drop = FALSE]
  }
  db_pcs <- if (!is.null(db_efa) && nrow(db_efa) > 0L) discover_sorted_morph_cols(db_efa, "^PC[0-9]+$") else character(0)
  db_ects <- if (!is.null(db_efa) && nrow(db_efa) > 0L) discover_sorted_morph_cols(db_efa, "^ECT_PC[0-9]+$") else character(0)
  efa_df <- if (!is.null(db_efa) && nrow(db_efa) > 0L && (length(db_pcs) >= 2L || length(db_ects) >= 2L)) db_efa else { if (!file.exists(opts$harmonics)) stop("Harmonics file not found: ", opts$harmonics); .read_csv_s04(opts$harmonics) }
  if (exists("quarantine_cauline_only_basal_cols_r", mode = "function")) efa_df <- quarantine_cauline_only_basal_cols_r(efa_df)
  pc_cols <- discover_sorted_morph_cols(efa_df, "^PC[0-9]+$"); ect_pc_cols <- discover_sorted_morph_cols(efa_df, "^ECT_PC[0-9]+$"); pca_cols <- if (length(pc_cols) >= 2L) pc_cols else ect_pc_cols
  if (length(pca_cols) < 2L) stop("Missing PCA columns in EFA/ECT table (need >= 2 PC/ECT_PC axes).")
  has_primary_pc <- complete.cases(efa_df[, pca_cols[seq_len(min(2L, length(pca_cols)))], drop = FALSE])
  has_ect_topo <- (if (length(ect_pc_cols) >= 2L) complete.cases(efa_df[, ect_pc_cols[1:2], drop = FALSE]) else rep(FALSE, nrow(efa_df))) | (if (all(c("solidity", "dissection_index") %in% names(efa_df))) is.finite(suppressWarnings(as.numeric(efa_df$solidity))) & is.finite(suppressWarnings(as.numeric(efa_df$dissection_index))) else rep(FALSE, nrow(efa_df)))
  has_caul_fb <- (if ("morph_tier_source" %in% names(efa_df)) (!is.na(efa_df$morph_tier_source) & efa_df$morph_tier_source == "Cauline_Only_Fallback") else rep(FALSE, nrow(efa_df))) | (if ("cauline_leaf_count" %in% names(efa_df)) (!is.na(efa_df$cauline_leaf_count) & suppressWarnings(as.integer(efa_df$cauline_leaf_count)) > 0L) else rep(FALSE, nrow(efa_df)))
  closed_df <- efa_df[which(has_primary_pc | has_ect_topo | has_caul_fb), , drop = FALSE]; if (!"plant_individual_id" %in% names(closed_df)) closed_df$plant_individual_id <- 0L
  if (any(duplicated(paste0(closed_df$catalogNumber, "_", closed_df$plant_individual_id)))) {
    disagg_leaf_df <- closed_df; .src_s04("morphometrics/fourier_parallel_utils.R", "aggregate_step03_otu_medians_fast")
    all_h <- unique(c(discover_sorted_morph_cols(disagg_leaf_df, "^[ABCD][0-9]+$"), pc_cols))
    sym_h <- c(discover_sorted_morph_cols(disagg_leaf_df, "^A[0-9]+$"), discover_sorted_morph_cols(disagg_leaf_df, "^D[0-9]+$")); if (length(sym_h) == 0L) sym_h <- pc_cols
    if (exists("aggregate_step03_otu_medians_fast", mode = "function")) {
      fast_agg <- aggregate_step03_otu_medians_fast(disagg_leaf_df, all_harm_cols = all_h, sym_names = sym_h)
      if (nrow(fast_agg) > 0L) {
        if (exists("reconcile_step03_basal_otu_medians", mode = "function")) fast_agg <- reconcile_step03_basal_otu_medians(fast_agg, disagg_leaf_df, all_harm_cols = all_h, sym_names = sym_h)
        ext_k <- setdiff(intersect(c("doy", "AR_inv", "radiate_head_fraction", "capitula_count", "corymb_head_count_est", "anthesis_head_count", "fruiting_head_count", "Flower_MANY", "Seed_Fruit_MANY", "plant_height_cm", "scape_to_basal_leaf_ratio", "is_bent_stem"), names(disagg_leaf_df)), names(fast_agg))
        if (length(ext_k) > 0L) {
          dk <- paste0(as.character(disagg_leaf_df$catalogNumber), "__", ifelse(is.na(disagg_leaf_df$plant_individual_id), 0L, as.integer(disagg_leaf_df$plant_individual_id)))
          fk <- paste0(as.character(fast_agg$catalogNumber), "__", ifelse(is.na(fast_agg$plant_individual_id), 0L, as.integer(fast_agg$plant_individual_id)))
          mi <- match(fk, dk); for (ec in ext_k) fast_agg[[ec]] <- disagg_leaf_df[[ec]][mi]
        }
        closed_df <- fast_agg
      }
    }
    if (!("cauline_leaf_count" %in% names(closed_df)) && exists("compute_separate_cauline_otu_track", mode = "function")) closed_df <- compute_separate_cauline_otu_track(disagg_leaf_df, closed_df)
  } else if (!"morph_tier_source" %in% names(closed_df)) closed_df$morph_tier_source <- "Basal_Rosette"
  if (!is.null(vouchers_df)) {
    v_sub <- vouchers_df[!duplicated(vouchers_df$catalogNumber), , drop = FALSE]; v_idx <- match(as.character(closed_df$catalogNumber), as.character(v_sub$catalogNumber))
    ow_v <- c("scientificName", "species_standardized", "species_raw", "infraspecific_taxon", "determiner_tier", "type_status", "is_type_specimen", "regional_group", "usda_symbol", "usda_county_status", "exsiccatae_key", "exsiccatae_taxonomic_conflict", "exsiccatae_gold_taxon",
              "typified_basionym", "verbatim_taxon_concept", "concept_synonymy_status", "identification_year", "is_open_or_hybrid_concept", "is_centroid_or_inst_coord", "coord_quarantine_reason", "coordinateUncertainty", "novel_entity_id", "original_portal_taxon", "reassignment_source_run_id", "reassignment_confidence", "is_reassigned_inbound")
    v_cols <- c(ow_v, "identifiedBy", "institutionCode", "county", "stateProvince", "decimalLatitude", "decimalLongitude", "doy", "spatial_balance_weight", "scale_source", "is_calibrated_mm", "corymb_head_count_est", "radiate_head_fraction", "anthesis_head_count", "fruiting_head_count", "Flower_MANY", "Seed_Fruit_MANY")
    for (col in intersect(names(v_sub), v_cols)) { vv <- v_sub[[col]][v_idx]; if (!col %in% names(closed_df)) closed_df[[col]] <- vv else { mv <- !is.na(vv) & nzchar(trimws(as.character(vv))) & (col %in% ow_v | is.na(closed_df[[col]])); closed_df[[col]][mv] <- vv[mv] } }
  }
  sp_cand <- rep("Unknown", nrow(closed_df)); for (sc in intersect(c("species_standardized", "scientificName", "species_raw"), names(closed_df))) { v <- standardize_packera_taxon(closed_df[[sc]]); m <- sp_cand == "Unknown" & !is.na(v) & v != "Unknown"; sp_cand[m] <- v[m] }
  closed_df$species_standardized <- sp_cand; closed_df$authority_weight <- compute_authority_precision_weights(closed_df)
  if ("regional_group" %in% names(closed_df) && exists("standardize_epa_l3_label_r", mode = "function")) closed_df$regional_group <- standardize_epa_l3_label_r(closed_df$regional_group)
  closed_df$spatial_balance_weight <- compute_spatial_balance_weights(closed_df, active_mask = (closed_df$authority_weight > 0), recompute = TRUE)
  if (exists("merge_voucher_phenophase_covariates", mode = "function")) closed_df <- merge_voucher_phenophase_covariates(closed_df, opts$harmonics, opts$vouchers)
  if (!isTRUE(opts$outline_only)) {
    if ("AR_inv" %in% names(closed_df)) closed_df$AR_inv <- suppressWarnings(as.numeric(closed_df$AR_inv))
    closed_df <- merge_reproductive_traits_by_individual(closed_df, opts$reproductive)
    closed_df <- merge_manifest_petiole_traits_by_individual(closed_df, file.path(dirname(opts$harmonics), "extracted_leaf_manifest.csv"))
    if (!("capitula_count" %in% names(closed_df)) && ("capitulum_count" %in% names(closed_df))) closed_df$capitula_count <- closed_df$capitulum_count
    if (any(c("capitula_count", "corymb_head_count_est") %in% names(closed_df))) {
      cc_n <- if ("capitula_count" %in% names(closed_df)) suppressWarnings(as.numeric(closed_df$capitula_count)) else rep(NA_real_, nrow(closed_df))
      ce_n <- if ("corymb_head_count_est" %in% names(closed_df)) suppressWarnings(as.numeric(closed_df$corymb_head_count_est)) else rep(NA_real_, nrow(closed_df))
      cc_n[!is.finite(cc_n)] <- NA_real_; ce_n[!is.finite(ce_n)] <- NA_real_; cc_eff <- ifelse(is.finite(cc_n) | is.finite(ce_n), pmax(cc_n, ce_n, na.rm = TRUE), NA_real_)
      closed_df$log1p_capitulum_count <- ifelse(is.finite(cc_eff) & cc_eff >= 1, round(log1p(cc_eff), 5), NA_real_)
    } else if ("log1p_capitulum_count" %in% names(closed_df)) closed_df$log1p_capitulum_count <- suppressWarnings(as.numeric(closed_df$log1p_capitulum_count))
  }
  closed_df <- mask_uncalibrated_step04_mm_cols(closed_df)
  allom_res <- test_and_correct_allometry(closed_df, correct_mode = opts$correct_allometry, permutations = opts$permutations, seed = opts$seed, r2_threshold = cfg_s04$allometry_r2_threshold, output_report = opts$allometry_report, output_plot = opts$allometry_plot, output_pairwise = opts$allometry_pairwise)
  if (!is.null(allom_res$df)) closed_df <- allom_res$df
  pc_cols <- discover_sorted_morph_cols(closed_df, "^PC[0-9]+$"); ect_pc_cols <- discover_sorted_morph_cols(closed_df, "^ECT_PC[0-9]+$"); pca_cols <- if (length(pc_cols) >= 2L) pc_cols else ect_pc_cols
  if (exists("assign_spatial_gathering_demes", mode = "function")) closed_df <- assign_spatial_gathering_demes(closed_df, deme_radius_km = 10.0)
  tgt_gen <- if (exists("resolve_target_genus_r", mode = "function")) resolve_target_genus_r() else "Packera"
  cand_taxa <- sort(unique(closed_df$species_standardized[!is.na(closed_df$species_standardized) & grepl(paste0("^", tgt_gen, "[[:space:]]+"), closed_df$species_standardized) & .is_non_novel_s04(closed_df)]))
  tx_n <- table(factor(closed_df$species_standardized, levels = cand_taxa)); target_taxa <- if (sum(tx_n >= 2L) >= 2L) names(tx_n[tx_n >= 2L]) else if (length(cand_taxa) > 0L) cand_taxa else sort(unique(stats::na.omit(closed_df$species_standardized)))
  is_intra_mode <- isTRUE(opts$intraspecific_mode) || (length(target_taxa) < 2L)
  feat_pools <- prepare_step04_standardized_features(closed_df, pca_cols, outline_only = isTRUE(opts$outline_only), intraspecific_mode = is_intra_mode)
  closed_df <- feat_pools$df; gmm_cols <- feat_pools$gmm_cols; cda_cols <- feat_pools$cda_cols
  std_plast_cols <- setdiff(grep("_std$", names(closed_df), value = TRUE), c("log_centsize_std", "petiole_length_mm_std", "lamina_trace_length_mm_std", "plant_height_cm_std"))
  if (exists("residualize_ontogenetic_phenophase_plasticity", mode = "function")) closed_df <- residualize_ontogenetic_phenophase_plasticity(closed_df, target_cols = unique(c(if (is_intra_mode) pca_cols else character(0), std_plast_cols)), ref_mask = (closed_df$authority_weight > 0) & .basal_primary_mask(closed_df), intraspecific_mode = is_intra_mode)
  gmm_res <- run_gmm_cluster_analysis(closed_df, gmm_cols, max_k = opts$max_k, use_clustvarsel = isTRUE(opts$use_clustvarsel), intraspecific_mode = is_intra_mode, seed = opts$seed, mfa_blocks = feat_pools$mfa_blocks)
  .write_atomic_csv_s04(gmm_res$bic_table, opts$output_report)
  if (!is.null(opts$output_flags) && nzchar(opts$output_flags)) .write_atomic_csv_s04(gmm_res$bic_table, file.path(dirname(opts$output_flags), "gmm_bic_model_selection.csv"))
  cda_res <- run_canonical_discriminant_analysis(closed_df, cda_cols, target_taxa, gmm_res = gmm_res, intraspecific_mode = is_intra_mode)
  tp_proj <- project_shared_subspace_step04(closed_df, cda_res, gmm_res, pca_cols); cda_res <- tp_proj$cda_res; gmm_res <- tp_proj$gmm_res
  if (exists("apply_step04_hgb_multiorgan_companion", mode = "function")) cda_res <- apply_step04_hgb_multiorgan_companion(closed_df, cda_res, feat_pools$hgb_cols, cda_cols, target_taxa, rep_dir = dirname(opts$output_report), seed = opts$seed)
  if (!is_intra_mode && is.null(cda_res$bf_prior_free_vs_given) && exists("compute_congener_core_capture_and_pf_bf_r", mode = "function")) cda_res <- compute_congener_core_capture_and_pf_bf_r(closed_df, cda_res)
  selected_features <- unique(c(cda_res$selected_features, gmm_res$selected_features)); if (length(selected_features) == 0L) selected_features <- cda_cols
  audited_df <- audit_misidentifications(closed_df, cda_res, gmm_res, selected_features = selected_features); if (exists("attach_step04_v2_audit_cols", mode = "function")) audited_df <- attach_step04_v2_audit_cols(audited_df, cda_res, gmm_res)
  audited_df$morph_stream_b_selected_vars <- if (!is.null(gmm_res$morph_stream_b_selected_vars)) as.character(gmm_res$morph_stream_b_selected_vars) else NA_character_
  audited_df$morph_stream_b_msr_boot_p <- if (!is.null(gmm_res$morph_stream_b_msr_boot_p) && is.finite(gmm_res$morph_stream_b_msr_boot_p)) round(as.numeric(gmm_res$morph_stream_b_msr_boot_p), 4) else NA_real_
  if (is_intra_mode && exists("run_step04_stream_a_confirmatory_cda_r", mode = "function")) tryCatch(run_step04_stream_a_confirmatory_cda_r(audited_df, cda_cols, out_csv = file.path(dirname(opts$output_report), "morph_stream_a_hypotheses.csv"), seed = opts$seed), error = function(e) warning("Step 04 Stream A audit note: ", e$message))
  audit_institutional_batch_effects(audited_df, output_csv = opts$output_batch_audit, selected_features = selected_features, pre_quarantine_audit = attr(closed_df, "batch_quarantine_audit"))
  rep_dir <- dirname(opts$output_report); eco_cda_res <- if (exists("run_supervised_ecoregion_cda", mode = "function")) run_supervised_ecoregion_cda(audited_df, cda_cols, gmm_res = gmm_res, output_summary_csv = file.path(rep_dir, "ecoregion_supervised_cda_summary.csv"), permutations = opts$permutations, seed = opts$seed) else NULL
  if (!is.null(eco_cda_res)) { audited_df$regional_group <- eco_cda_res$ecoregion_vec; audited_df$ecoregion_cda_predicted <- eco_cda_res$ecoregion_cda_predicted; audited_df$ecoregion_cda_posterior_prob <- eco_cda_res$ecoregion_cda_posterior_prob; audited_df$ecoregion_can1 <- eco_cda_res$ecoregion_can1; audited_df$ecoregion_can2 <- eco_cda_res$ecoregion_can2; audited_df$ecoregion_loocv_accuracy <- eco_cda_res$loocv_accuracy }
  if (exists("quarantine_step04_cauline_only_outputs_r", mode = "function")) audited_df <- quarantine_step04_cauline_only_outputs_r(audited_df)
  manova_res <- if (exists("run_multivariate_manova_audit", mode = "function")) run_multivariate_manova_audit(audited_df, cda_cols, gmm_res, output_group_csv = file.path(rep_dir, "manova_group_significance.csv"), output_pairwise_csv = file.path(rep_dir, "manova_pairwise_posthoc.csv"), include_gmm_clusters = FALSE) else NULL
  lead_cols <- intersect(c("catalogNumber", "plant_individual_id", "novel_entity_id", "leaf_id", "basal_leaf_count", "cauline_leaf_count", "morph_tier_source", "pixels_per_mm", "is_calibrated_mm", "scale_source", "species_raw", "species_standardized", "infraspecific_taxon", "original_portal_taxon", "reassignment_source_run_id", "reassignment_confidence", "is_reassigned_inbound", "typified_basionym", "verbatim_taxon_concept", "concept_synonymy_status", "identification_year", "is_open_or_hybrid_concept", "is_centroid_or_inst_coord", "coord_quarantine_reason", "coordinateUncertainty", "identifiedBy", "determiner_tier", "anchor_tier_source", "type_status", "is_type_specimen", "is_promoted_bronze", "has_empirical_type_anchor", "authority_weight", "spatial_balance_weight", "population_deme_id", "deme_n_specimens", "cda_predicted_taxon", "cda_posterior_prob", "linear_cda_predicted_taxon", "linear_cda_posterior_prob", "hgb_predicted_taxon", "hgb_posterior_prob", "pf_hgb_predicted_taxon", "pf_hgb_posterior_prob", "pf_lda_predicted_taxon", "pf_lda_posterior_prob", "complex_local_taxon", "rare_taxon_lr_alert", "rare_taxon_lr_score", "morph_spatial_cv_acc", "morph_loio_cv_acc", "student_t_gmm_k", "student_t_2dbic", "cda_oof_posterior_prob", "cda_given_taxon_prob", "cda_sympatric_best_taxon", "cda_sympatric_posterior_prob", "cda_sympatric_bf_vs_given", "bf_prior_free_vs_given", "p_prior_free_given", "congener_core_capture", "multiramet_sheet_consistent", "n_concordant_organ_blocks", "n_observed_organ_blocks", "retains_given_non_foliar", "target_congener_gold_d2", "cl_target_threshold", "self_morph_mahal_d2", "self_morph_df", "self_morph_neff", "cda_second_taxon", "cda_second_posterior_prob", "cda_posterior_margin", "type_morph_mahal_d2", "nearest_type_morph_taxon", "nearest_type_basionym", "nearest_type_basionym_d2", "type_morph_concordance", "is_typical_morphotype", "min_congener_mahal_d2", "min_congener_taxon", "open_set_novelty_p", "open_set_df", "conformal_prediction_set", "is_confident_label_noise", "loocv_accuracy", "ecoregion_loocv_accuracy", "selected_morph_features", "is_passive", "morphometric_outlier_flag", "misidentification_flag", "triage_priority", "discordance_reason", "gmm_cluster", "gmm_uncertainty", "can1", "can2", "can3", "ecoregion_cda_predicted", "ecoregion_cda_posterior_prob", "ecoregion_can1", "ecoregion_can2", pc_cols, "Cauline_PC1", "Cauline_PC2", "Cauline_PC3", paste0("ECT_PC", seq_len(8L)), "Cauline_ECT_PC1", "Cauline_ECT_PC2", "ect_lobe_complexity", "cauline_ect_lobe_complexity", "heteroblasty_ect_distance", "PC1_raw_individual", "PC2_raw_individual", "centroid_size", "log_centsize", "log_centsize_mm", "solidity", "q25_solidity", "dissection_index", "dissected_leaf_fraction", "basal_cordate_index", "terminal_lobe_area_frac", "margin_serration_index", "margin_tooth_acuteness", "base_angle_deg", "apex_angle_deg", "lamina_curvature", "within_rosette_efa_dispersion", "heteroblasty_efa_distance", "cauline_solidity_med", "cauline_dissection_index_med", "cauline_aspect_ratio_med", "cauline_blade_length_mm", "basal_vs_cauline_length_ratio", "basal_vs_cauline_solidity_delta", "petiole_length_mm", "petiole_length_mm_std", "blade_length_mm", "lamina_trace_length_mm", "lamina_trace_length_mm_std", "petiole_to_blade_ratio", "petiole_to_blade_ratio_std", "blade_cie_l_q85_sheet_delta", "blade_cie_l_sheet_delta", "basal_zone_cie_l_delta", "abaxial_cie_l_sheet_delta", "abaxial_leaf_fraction", "is_abaxial_pressed_leaf", "blade_cie_l_norm", "blade_cie_l_sd", "blade_cie_a_delta", "blade_cie_b_delta", "blade_cie_a_browning_delta", "blade_cie_b_yellowing_delta", "AR_inv", "AR_inv_std", "radiate_head_fraction", "radiate_head_fraction_std", "log1p_capitulum_count", "log1p_capitulum_count_std", "corymb_head_count_est", "anthesis_head_count", "fruiting_head_count", "Flower_MANY", "Seed_Fruit_MANY", "plant_height_cm", "plant_height_cm_std", "scape_to_basal_leaf_ratio", "scape_to_basal_leaf_ratio_std", "is_bent_stem", "reproductive_trait_status", "capitula_count", "involucre_height_px", "involucre_width_px", "involucre_height_mm", "involucre_width_mm"), names(audited_df))
  out_df <- audited_df[, c(lead_cols, setdiff(names(audited_df), lead_cols))]; .write_atomic_csv_s04(out_df, opts$output_flags, use_dt = TRUE, na = "")
  if (exists("persist_step04_to_sqlite", mode = "function")) tryCatch(persist_step04_to_sqlite(out_df, opts$vouchers, focal_taxon = opts$focal_taxon, intraspecific_mode = is_intra_mode), error = function(e) warning("SQLite Step 04 persistence note: ", e$message))
  tryCatch({
    if (exists("generate_step04_pub_figures", mode = "function")) {
      if (!is.null(opts$ecoregion_plot) && identical(as.character(opts$ecoregion_plot)[1L], "outputs/figures/fig04c_ecoregion_and_batch_audit.png") && !is.null(opts$output_plot) && nzchar(opts$output_plot) && !identical(dirname(normalizePath(opts$output_plot, mustWork = FALSE)), dirname(normalizePath(opts$ecoregion_plot, mustWork = FALSE)))) opts$ecoregion_plot <- file.path(dirname(opts$output_plot), basename(opts$ecoregion_plot))
      generate_step04_pub_figures(audited_df, cda_res, gmm_res, NULL, opts$output_plot, eco_cda_res = eco_cda_res, manova_res = manova_res, batch_csv = opts$output_batch_audit, ecoregion_plot_path = opts$ecoregion_plot)
      canon_04b <- file.path(resolve_active_figures_dir(NULL, opts$output_plot), "fig04b_gmm_cda_morphometrics.png")
      if (!is.null(opts$output_plot) && nzchar(opts$output_plot) && !file.exists(opts$output_plot) && file.exists(canon_04b)) file.copy(canon_04b, opts$output_plot, overwrite = TRUE)
    }
  }, error = function(e) warning("Step 04 publication figures export warning: ", e$message))
  invisible(out_df)
}
if (sys.nframe() == 0) run_gmm_morphotools_pipeline(parse_args_robust())
