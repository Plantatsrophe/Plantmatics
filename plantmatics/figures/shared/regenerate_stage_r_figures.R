#!/usr/bin/env Rscript
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/figures/shared/regenerate_stage_r_figures.R
# Read-only in-place R figure and HTML dashboard regenerator for Steps 03 to 07
# and Novel Taxa consensus evaluation. Uses plantmatics_par_lapply() with fork-safe
# file paths (never passing terra/sf external pointers across fork boundaries)
# and performs zero SQLite mutations. Pure POSIX ERE; 300-DPI PNG-only.
# ==============================================================================

suppressPackageStartupMessages({
  for (.pkg in c("ggplot2", "ggrepel", "patchwork", "dplyr", "readr", "ape", "cluster")) {
    if (requireNamespace(.pkg, quietly = TRUE)) library(.pkg, character.only = TRUE)
  }
})

for (.src_f in c(
  "plantmatics/core/r_bridge/db_utils.R",
  "plantmatics/figures/shared/theme_plantmatics_pub.R",
  "plantmatics/figures/shared/pub_figures_utils.R",
  "plantmatics/morphometrics/dissected_and_eco/pub_ecoregion_manova_utils.R",
  "plantmatics/figures/morph_plates/step03_figures.R",
  "plantmatics/figures/morph_plates/step04_figures.R",
  "plantmatics/figures/eco_geno_plates/step05_figures.R",
  "plantmatics/genomics/phylo/step06_phylogenomics_utils.R",
  "plantmatics/genomics/phylo/step06_model_selection.R",
  "plantmatics/genomics/phylo/step06_public_backbone.R",
  "plantmatics/genomics/phylo/step06_sensitivity_and_regen_utils.R",
  "plantmatics/figures/eco_geno_plates/step06_figures.R",
  "plantmatics/figures/eco_geno_plates/step06_tier_figures.R",
  "plantmatics/figures/eco_geno_plates/step06c_figures.R",
  "plantmatics/figures/synth_plates/step07_figures.R",
  "plantmatics/synthesis/triage/07_triage_dashboard_synthesis.R"
)) {
  if (file.exists(.src_f)) source(.src_f)
}

.read_csv_opt <- function(p) {
  if (is.null(p) || !nzchar(p) || !file.exists(p) || isTRUE(file.info(p)$size <= 4L)) return(NULL)
  tryCatch(utils::read.csv(p, stringsAsFactors = FALSE, check.names = FALSE), error = function(e) NULL)
}

.parse_regen_args <- function(args = commandArgs(trailingOnly = TRUE)) {
  out <- list(mode = "stage", stage_dir = "", focal_taxon = "", run_id = "", db = "data/plantmatics.sqlite", intraspecific = FALSE, threads = NA_integer_)
  i <- 1L
  while (i <= length(args)) {
    k <- args[i]
    if (k == "--intraspecific-mode") { out$intraspecific <- TRUE; i <- i + 1L; next }
    if (i < length(args)) {
      v <- args[i + 1L]
      if (k == "--mode") out$mode <- v
      else if (k == "--stage-dir") out$stage_dir <- v
      else if (k == "--focal-taxon") out$focal_taxon <- v
      else if (k == "--run-id") out$run_id <- v
      else if (k == "--db") out$db <- v
      else if (k %in% c("-j", "--threads", "--workers")) out$threads <- suppressWarnings(as.integer(v))
      i <- i + 2L
    } else i <- i + 1L
  }
  if (is.finite(out$threads) && out$threads >= 1L) {
    Sys.setenv(PLANTMATICS_MAX_WORKERS = as.character(out$threads), PLANTMATICS_MAX_WORKERS = as.character(out$threads))
  }
  out
}

.regen_step03 <- function(tables_dir, fig_dir) {
  spec_csv <- file.path(tables_dir, "leaf_efa_harmonics.csv")
  efa_csv <- file.path(tables_dir, "leaf_efa_harmonics_individual.csv")
  spec_df <- .read_csv_opt(spec_csv); efa_df <- .read_csv_opt(efa_csv)
  if (is.null(spec_df) || nrow(spec_df) == 0L) return(invisible(FALSE))
  if (is.null(efa_df) || nrow(efa_df) == 0L) efa_df <- spec_df
  h_cols <- grep("^[ABCD][0-9]+$", names(efa_df), value = TRUE)
  sym_cols <- grep("^(A|D)[0-9]+$", names(spec_df), value = TRUE)
  harm_mat <- if (length(h_cols) >= 4L) as.matrix(efa_df[, h_cols, drop = FALSE]) else NULL
  pca_fit <- NULL
  if (length(sym_cols) >= 4L) {
    xm <- as.matrix(spec_df[, sym_cols, drop = FALSE]); storage.mode(xm) <- "double"
    ok <- stats::complete.cases(xm)
    if (sum(ok) >= 4L) pca_fit <- tryCatch(stats::prcomp(xm[ok, , drop = FALSE], center = TRUE, scale. = FALSE), error = function(e) NULL)
  }
  generate_step03_pub_figures(efa_df, spec_df, harm_mat, pca_fit, fig_dir, spec_csv, pca_fit)
  invisible(TRUE)
}

.regen_step04 <- function(tables_dir, rep_dir, fig_dir) {
  aud_df <- .read_csv_opt(file.path(tables_dir, "morphometric_flags.csv"))
  if (is.null(aud_df) || nrow(aud_df) == 0L) return(invisible(FALSE))
  al_sig <- .read_csv_opt(file.path(rep_dir, "allometry_significance_audit.csv"))
  al_pw <- .read_csv_opt(file.path(rep_dir, "allometry_pairwise_trajectories.csv"))
  r2_sz <- 0.0; p_sz <- 1.0; r2_in <- 0.0; p_in <- 1.0; sc_tier <- "verified_ruler"
  if (!is.null(al_sig) && nrow(al_sig) > 0L && "Term" %in% names(al_sig)) {
    i_s <- which(al_sig$Term == "log_centsize")[1L]; i_x <- grep(":", al_sig$Term)[1L]
    if (!is.na(i_s)) { r2_sz <- as.numeric(al_sig$R2[i_s]); p_sz <- as.numeric(al_sig$p_value[i_s]) }
    if (!is.na(i_x)) { r2_in <- as.numeric(al_sig$R2[i_x]); p_in <- as.numeric(al_sig$p_value[i_x]) }
    if ("Scale_Tier" %in% names(al_sig) && nzchar(as.character(al_sig$Scale_Tier[1L]))) sc_tier <- as.character(al_sig$Scale_Tier[1L])
  }
  render_step04_allometry_png(aud_df, r2_size = r2_sz, p_size = p_sz, r2_int = r2_in, output_path = file.path(fig_dir, "fig04a_foliar_allometry_audit.png"), p_int = p_in, pairwise_df = al_pw, scale_tier = sc_tier, corrected = any(grepl("^allom_resid_", names(aud_df))))
  bic_df <- .read_csv_opt(file.path(tables_dir, "gmm_bic_model_selection.csv"))
  best_k <- if (!is.null(bic_df) && "optimal_K_merged" %in% names(bic_df) && any(is.finite(as.numeric(bic_df$optimal_K_merged)))) as.integer(stats::na.omit(as.numeric(bic_df$optimal_K_merged))[1L])
    else if ("gmm_cluster" %in% names(aud_df)) max(1L, length(unique(stats::na.omit(aud_df$gmm_cluster)))) else 1L
  sel_f <- if ("selected_morph_features" %in% names(aud_df) && any(nzchar(as.character(aud_df$selected_morph_features)))) unique(unlist(strsplit(as.character(stats::na.omit(aud_df$selected_morph_features)[1L]), "[;,]"))) else intersect(c("PC1", "PC2", "ECT_PC1", "ECT_PC2", "solidity", "aspect_ratio"), names(aud_df))
  gmm_res <- list(best_k = best_k, bic_table = bic_df, cluster = aud_df$gmm_cluster, uncertainty = aud_df$gmm_uncertainty, selected_features = sel_f)
  loocv_v <- if ("loocv_accuracy" %in% names(aud_df) && any(is.finite(as.numeric(aud_df$loocv_accuracy)))) stats::median(as.numeric(aud_df$loocv_accuracy), na.rm = TRUE) else NA_real_
  cda_res <- list(loocv_accuracy = loocv_v, selected_features = sel_f, predicted = aud_df$cda_predicted_taxon)
  mv_g <- .read_csv_opt(file.path(rep_dir, "manova_group_significance.csv"))
  mv_p <- .read_csv_opt(file.path(rep_dir, "manova_pairwise_posthoc.csv"))
  manova_res <- if (!is.null(mv_g)) list(group_table = mv_g, pairwise_table = mv_p) else NULL
  eco_sum <- .read_csv_opt(file.path(rep_dir, "ecoregion_supervised_cda_summary.csv"))
  eco_cda_res <- if ("ecoregion_can1" %in% names(aud_df)) list(ecoregion_vec = aud_df$regional_group, ecoregion_can1 = aud_df$ecoregion_can1, ecoregion_can2 = aud_df$ecoregion_can2, loocv_accuracy = if ("ecoregion_loocv_accuracy" %in% names(aud_df)) stats::median(as.numeric(aud_df$ecoregion_loocv_accuracy), na.rm = TRUE) else NA_real_, summary_df = eco_sum) else NULL
  batch_csv <- file.path(rep_dir, "institutional_batch_effect_audit.csv")
  generate_step04_pub_figures(aud_df, cda_res, gmm_res, fig_dir, file.path(fig_dir, "fig04b_gmm_cda_morphometrics.png"), eco_cda_res = eco_cda_res, manova_res = manova_res, batch_csv = if (file.exists(batch_csv)) batch_csv else NULL, ecoregion_plot_path = file.path(fig_dir, "fig04c_ecoregion_and_batch_audit.png"))
  invisible(TRUE)
}

.build_fast_sdm_curves_regen <- function(vdf, ens_r, mx_r, perf_df) {
  out <- list(roc_df = NULL, boyce_df = NULL, resp_df = NULL)
  if (is.null(ens_r) || !requireNamespace("terra", quietly = TRUE)) return(out)
  lon <- suppressWarnings(as.numeric(if ("decimalLongitude" %in% names(vdf)) vdf$decimalLongitude else vdf$longitude))
  lat <- suppressWarnings(as.numeric(if ("decimalLatitude" %in% names(vdf)) vdf$decimalLatitude else vdf$latitude))
  quar <- if ("is_centroid_or_inst_coord" %in% names(vdf)) tolower(trimws(as.character(vdf$is_centroid_or_inst_coord))) %in% c("true", "1", "t", "yes") else rep(FALSE, nrow(vdf))
  ok <- is.finite(lon) & is.finite(lat) & !quar & lon >= -170 & lon <= -45 & lat >= 15 & lat <= 75
  if (sum(ok) < 5L) return(out)
  pts_5070 <- tryCatch({
    sv <- terra::vect(cbind(lon[ok], lat[ok]), crs = "EPSG:4326")
    terra::project(sv, terra::crs(ens_r))
  }, error = function(e) NULL)
  if (is.null(pts_5070)) return(out)
  p_ens <- suppressWarnings(as.numeric(terra::extract(ens_r, pts_5070)[, 2L])); p_ens <- p_ens[is.finite(p_ens)]
  bg_v <- suppressWarnings(as.numeric(terra::spatSample(ens_r, size = 4000L, method = "regular", na.rm = TRUE)[, 1L])); bg_v <- bg_v[is.finite(bg_v)]
  if (length(p_ens) >= 5L && length(bg_v) >= 50L) {
    roc_one <- function(pv, bv, nm) {
      ths <- seq(1, 0, length.out = 101L)
      data.frame(fpr = vapply(ths, function(t) mean(bv >= t), numeric(1)), tpr = vapply(ths, function(t) mean(pv >= t), numeric(1)), model = nm, stringsAsFactors = FALSE)
    }
    rl <- list(roc_one(p_ens, bg_v, "Ensemble"))
    if (!is.null(mx_r)) {
      p_mx <- suppressWarnings(as.numeric(terra::extract(mx_r, pts_5070)[, 2L])); p_mx <- p_mx[is.finite(p_mx)]
      bg_mx <- suppressWarnings(as.numeric(terra::spatSample(mx_r, size = 4000L, method = "regular", na.rm = TRUE)[, 1L])); bg_mx <- bg_mx[is.finite(bg_mx)]
      if (length(p_mx) >= 5L && length(bg_mx) >= 50L) rl[[length(rl) + 1L]] <- roc_one(p_mx, bg_mx, "MaxEnt")
    }
    out$roc_df <- do.call(rbind, rl)
    brks <- seq(min(c(p_ens, bg_v)), max(c(p_ens, bg_v)), length.out = 12L)
    if (diff(range(brks)) > 1e-4) {
      mids <- 0.5 * (brks[-1L] + brks[-length(brks)])
      pf <- as.numeric(graphics::hist(p_ens, breaks = brks, plot = FALSE)$counts) / length(p_ens)
      ef <- as.numeric(graphics::hist(bg_v, breaks = brks, plot = FALSE)$counts) / length(bg_v)
      keep_b <- ef > 0.005
      if (sum(keep_b) >= 4L) out$boyce_df <- data.frame(suitability = mids[keep_b], pe_ratio = pf[keep_b] / ef[keep_b], stringsAsFactors = FALSE)
    }
    v_all <- vdf[ok, , drop = FALSE]
    p_ex_all <- suppressWarnings(as.numeric(terra::extract(ens_r, pts_5070)[, 2L]))
    cand_v <- unique(c(if (!is.null(perf_df)) c(as.character(perf_df$Top_Climatic_Predictor[1L]), as.character(perf_df$Top_Edaphic_Predictor[1L])) else character(0), "fine_soil_ph", "bio1_temp_mean", "bio12_precip_annual", "lithic_outcrop_index"))
    cand_v <- intersect(cand_v[!is.na(cand_v) & nzchar(cand_v)], names(v_all))
    cand_v <- cand_v[seq_len(min(3L, length(cand_v)))]
    if (length(cand_v) >= 1L) {
      lbls <- if (exists("format_predictor_labels", mode = "function")) format_predictor_labels(cand_v) else cand_v
      rr <- lapply(seq_along(cand_v), function(vi) {
        xv <- suppressWarnings(as.numeric(v_all[[cand_v[vi]]]))
        ok_x <- is.finite(xv) & is.finite(p_ex_all)
        if (sum(ok_x) < 8L || stats::sd(xv[ok_x]) < 1e-6) return(NULL)
        xg <- seq(stats::quantile(xv[ok_x], 0.02), stats::quantile(xv[ok_x], 0.98), length.out = 60L)
        lo_f <- tryCatch(stats::loess(y ~ x, data = data.frame(x = xv[ok_x], y = p_ex_all[ok_x]), span = 0.75), error = function(e) NULL)
        pred_lo <- if (!is.null(lo_f)) tryCatch(suppressWarnings(as.numeric(stats::predict(lo_f, newdata = data.frame(x = xg)))), error = function(e) NULL) else NULL
        yh <- if (!is.null(pred_lo) && any(is.finite(pred_lo))) pmin(1.0, pmax(0.0, pred_lo)) else tryCatch(pmin(1.0, pmax(0.0, as.numeric(stats::approx(xv[ok_x], p_ex_all[ok_x], xout = xg, ties = mean, rule = 2)$y))), error = function(e) rep(mean(p_ex_all[ok_x]), length(xg)))
        yh[!is.finite(yh)] <- mean(p_ex_all[ok_x])
        data.frame(predictor = cand_v[vi], var_label = lbls[vi], x_val = xg, suitability = yh, model = "Ensemble", stringsAsFactors = FALSE)
      })
      rr <- Filter(Negate(is.null), rr)
      if (length(rr) > 0L) out$resp_df <- do.call(rbind, rr)
    }
  }
  out
}

.regen_step05 <- function(tables_dir, rep_dir, rast_dir, fig_dir, focal_taxon, is_intra) {
  vdf <- .read_csv_opt(file.path(tables_dir, "multimodal_conflict_flags.csv"))
  if (is.null(vdf) || nrow(vdf) == 0L) return(invisible(FALSE))
  niche_df <- .read_csv_opt(file.path(rep_dir, "multimodal_spatial_rf_summary.csv"))
  ibe_df <- .read_csv_opt(file.path(rep_dir, "isolation_by_environment_summary.csv"))
  vp_df <- .read_csv_opt(file.path(rep_dir, "variance_partitioning_summary.csv"))
  perf_df <- .read_csv_opt(file.path(rep_dir, "sdm_model_performance.csv"))
  saved_imp <- .read_csv_opt(file.path(rep_dir, "srf_feature_importance.csv"))
  grp_v <- resolve_plot_group_labels(vdf)
  env_cols <- grep("^(lithic_outcrop_index|wetland_seepage_index|fine_soil_|fine_bedrock_|topo_|bio[0-9]+|soil_ca_mg)", names(vdf), value = TRUE)
  env_cols <- env_cols[!grepl("_buffer($|_)", env_cols)]
  imp_df <- if (!is.null(saved_imp) && nrow(saved_imp) > 0L) saved_imp else if (length(env_cols) > 0L) {
    sc <- vapply(env_cols, function(cl) {
      xv <- suppressWarnings(as.numeric(vdf[[cl]])); ok <- is.finite(xv) & !is.na(grp_v)
      if (sum(ok) < 8L) return(0.0)
      if (length(unique(grp_v[ok])) >= 2L) {
        kt <- tryCatch(stats::kruskal.test(xv[ok] ~ factor(grp_v[ok]))$statistic, error = function(e) NA_real_)
        if (is.finite(kt)) return(as.numeric(kt) / max(1.0, sum(ok) - 1.0))
      }
      stats::IQR(xv[ok], na.rm = TRUE) / max(1e-6, abs(stats::median(xv[ok], na.rm = TRUE)) + stats::sd(xv[ok], na.rm = TRUE))
    }, numeric(1))
    ord_c <- env_cols[order(-sc)]; keep_c <- character(0)
    for (cc in ord_c) {
      if (length(keep_c) == 0L) { keep_c <- cc; next }
      vn <- suppressWarnings(as.numeric(vdf[[cc]]))
      ok_r <- all(vapply(keep_c, function(kc) { vo <- suppressWarnings(as.numeric(vdf[[kc]])); m <- is.finite(vn) & is.finite(vo); if (sum(m) < 8L) TRUE else abs(suppressWarnings(stats::cor(vn[m], vo[m], method = "spearman"))) <= 0.70 }, logical(1)))
      if (isTRUE(ok_r)) keep_c <- c(keep_c, cc)
    }
    data.frame(variable = keep_c, importance = sc[keep_c], stringsAsFactors = FALSE)
  } else NULL
  srf_res <- list(importance = imp_df, ibe_summary = ibe_df, variance_partition = vp_df)
  niche_res <- list(summary = niche_df)
  render_step05a_ecological_niche_png(vdf, srf_res = srf_res, niche_res = niche_res, out_plot_path = file.path(fig_dir, "fig05a_ecological_niche_and_rf_importance.png"), render_fig05d = FALSE)
  render_step05d_substrate_niche_png(df = vdf, figures_dir = fig_dir)
  hop_sel <- .read_csv_opt(file.path(rep_dir, "hopkins_circular_model_selection.csv"))
  ph_sum <- .read_csv_opt(file.path(rep_dir, "phenological_anomaly_summary.csv"))
  base_info <- if (!is.null(hop_sel) && nrow(hop_sel) > 0L) {
    ib <- which.min(suppressWarnings(as.numeric(hop_sel$Delta_AICc)))
    list(selected_model = as.character(hop_sel$Model[ib]), slope_lat = as.numeric(hop_sel$Slope_Lat_d_per_deg[ib]))
  } else NULL
  render_step05b_hopkins_phenology_png(vdf, baseline_info = base_info, out_pheno_path = file.path(fig_dir, "fig05b_hopkins_circular_phenology.png"), pheno_summary = ph_sum)
  ens_files <- if (dir.exists(rast_dir)) sort(list.files(rast_dir, pattern = "^sdm_.*_ensemble\\.tif$", full.names = TRUE)) else character(0)
  focal_r <- NULL; multi_r <- NULL; curves <- list(roc_df = NULL, boyce_df = NULL, resp_df = NULL); eff_ft <- focal_taxon
  if (length(ens_files) > 0L && requireNamespace("terra", quietly = TRUE)) {
    nm_from_f <- function(fp) {
      raw <- sub("^sdm_(.*)_ensemble\\.tif$", "\\1", basename(fp))
      if (!is.null(perf_df) && "Taxon_or_Morphotype" %in% names(perf_df)) {
        hit <- perf_df$Taxon_or_Morphotype[tolower(gsub("[^A-Za-z0-9]+", "_", perf_df$Taxon_or_Morphotype)) == tolower(raw)]
        if (length(hit) > 0L) return(as.character(hit[1L]))
      }
      if (grepl("^ecotype_", raw, ignore.case = TRUE)) return(sub("^ecotype_", "Ecotype_", raw, ignore.case = TRUE))
      sp_guess <- gsub("_", " ", raw); substr(sp_guess, 1L, 1L) <- toupper(substr(sp_guess, 1L, 1L)); sp_guess
    }
    r_map <- stats::setNames(lapply(ens_files, terra::rast), vapply(ens_files, nm_from_f, character(1)))
    if (!nzchar(eff_ft)) eff_ft <- if (!is.null(perf_df) && nrow(perf_df) > 0L && (perf_df$Taxon_or_Morphotype[1L] %in% names(r_map))) as.character(perf_df$Taxon_or_Morphotype[1L]) else names(r_map)[1L]
    f_hit <- if (eff_ft %in% names(r_map)) eff_ft else names(r_map)[1L]
    ens_f_path <- ens_files[match(f_hit, names(r_map))]
    mx_f_path <- sub("_ensemble\\.tif$", "_maxent_cloglog.tif", ens_f_path)
    mx_r <- if (file.exists(mx_f_path)) terra::rast(mx_f_path) else r_map[[f_hit]]
    focal_r <- list(maxent = mx_r, ensemble = r_map[[f_hit]])
    eco_m <- grepl("^Ecotype_", names(r_map))
    if (length(r_map) >= 2L) multi_r <- if (sum(eco_m) >= 2L) r_map[eco_m] else r_map
    curves <- .build_fast_sdm_curves_regen(vdf, r_map[[f_hit]], mx_r, perf_df)
    eff_ft <- f_hit
  }
  render_step05c_sdm_suitability_png(df = vdf, focal_rasters = focal_r, multi_rasters = multi_r, perf_df = perf_df, resp_df = curves$resp_df, roc_df = curves$roc_df, boyce_df = curves$boyce_df, figures_dir = fig_dir, focal_taxon = eff_ft, out_sdm_path = file.path(fig_dir, "fig05c_sdm_suitability_and_distribution_map.png"))
  invisible(TRUE)
}

.regen_step06 <- function(rep_dir, geno_dir, tables_dir, fig_dir, db_path, run_id, focal_taxon, is_intra) {
  fig_a <- file.path(fig_dir, "fig06a_genomic_pcoa_tree_concordance.png")
  fig_b <- file.path(fig_dir, "fig06b_reticulation_gdi_landscape.png")
  fig_c <- file.path(fig_dir, "fig06c_cytonuclear_paralog_cytotype_audit.png")
  tm_json <- if (file.exists(file.path(geno_dir, "genomic_tier_manifest.json"))) file.path(geno_dir, "genomic_tier_manifest.json") else file.path(rep_dir, "genomic_tier_manifest.json")
  tm <- if (file.exists(tm_json) && requireNamespace("jsonlite", quietly = TRUE)) tryCatch(jsonlite::fromJSON(tm_json, simplifyVector = TRUE), error = function(e) NULL) else NULL
  if (!is.null(tm) && !is.null(tm$active_genomic_tier) && tm$active_genomic_tier %in% c("Tier_2_Public_HybSeq", "Tier_3_Public_MultiLocus", "Tier_4_Cytology_Gap")) {
    if (!exists("run_step06_dynamic_public_tier", mode = "function") && file.exists("plantmatics/genomics/phylo/step06_dynamic_tier_engine.R")) source("plantmatics/genomics/phylo/step06_dynamic_tier_engine.R")
    opts6 <- list("raw-genomics-dir" = "data/genomics", "genomics-dir" = "data/genomics", "parsed-dir" = rep_dir, "out-dir" = geno_dir, "tables-dir" = tables_dir, "output-figures" = fig_dir, "figure-a" = fig_a, "figure-b" = fig_b, "figure-c" = fig_c, "vouchers" = file.path(tables_dir, "curated_vouchers.csv"), "focal-taxon" = focal_taxon, "intraspecific-mode" = is_intra, "run-id" = run_id, "db" = db_path, demo = TRUE, figures_only = TRUE)
    run_step06_dynamic_public_tier(tm, opts6, "data/genomics", rep_dir, geno_dir, "", fig_dir, db_path)
    return(invisible(TRUE))
  }
  samp_csv <- file.path(rep_dir, "parsed_genomic_samples.csv"); dos_tsv <- file.path(rep_dir, "allele_dosage_matrix.tsv")
  assign_df <- .read_csv_opt(file.path(geno_dir, "genomic_assignments.csv"))
  if (is.null(assign_df) || !file.exists(samp_csv) || !file.exists(dos_tsv)) return(invisible(FALSE))
  samples_df <- utils::read.csv(samp_csv, stringsAsFactors = FALSE)
  pass_df <- samples_df[!is.na(samples_df$geno_quality_pass) & as.integer(samples_df$geno_quality_pass) == 1L, , drop = FALSE]
  if (nrow(pass_df) < 3L) return(invisible(FALSE))
  dos_df <- readr::read_tsv(dos_tsv, show_col_types = FALSE, progress = FALSE)
  common_ids <- intersect(as.character(pass_df$genetic_sample_id), as.character(dos_df$genetic_sample_id))
  if (length(common_ids) < 3L) return(invisible(FALSE))
  pass_df <- pass_df[match(common_ids, as.character(pass_df$genetic_sample_id)), , drop = FALSE]
  dos_mat <- as.matrix(dos_df[match(common_ids, as.character(dos_df$genetic_sample_id)), setdiff(names(dos_df), "genetic_sample_id"), drop = FALSE]); storage.mode(dos_mat) <- "double"; rownames(dos_mat) <- common_ids
  ma <- match(as.character(pass_df$genetic_sample_id), as.character(assign_df$genetic_sample_id))
  for (cl in intersect(c("pam_cluster", "coancestry_cluster", "geno_predicted_taxon", "geno_posterior_prob"), names(assign_df))) pass_df[[cl]] <- assign_df[[cl]][ma]
  ord_prep <- prepare_step06_regen_ordination_r(pass_df, dos_mat, rep_dir, is_intra = is_intra); pass_df <- ord_prep$pass_df; eig_pct <- ord_prep$eig_pct; d_mat <- ord_prep$d_mat
  mf_p <- file.path(rep_dir, "genomic_manifest.json")
  mf_o <- if (file.exists(mf_p) && requireNamespace("jsonlite", quietly = TRUE)) tryCatch(jsonlite::fromJSON(mf_p), error = function(e) list()) else list()
  tree_files <- as.character(unlist(mf_o$tree_files))
  if (length(tree_files) == 0L && dir.exists("data/genomics/snpsaurus_nextrad")) {
    cand_tf <- sort(list.files("data/genomics/snpsaurus_nextrad", full.names = TRUE, recursive = FALSE))
    tree_files <- cand_tf[grepl("^RAxML_bestTree|\\.(treefile|tre|nwk|tree)$", basename(cand_tf), ignore.case = TRUE)]
  }
  tr_ml <- if (exists(".extract_phylo_metrics", mode = "function")) .extract_phylo_metrics(tree_files, pass_df)$tree else NULL
  if (is.null(tr_ml)) tr_ml <- tryCatch(ape::bionj(stats::as.dist(d_mat)), error = function(e) NULL)
  q_mat <- NULL
  if ("q_admixture_json" %in% names(assign_df) && requireNamespace("jsonlite", quietly = TRUE)) {
    pq <- lapply(as.character(assign_df$q_admixture_json[ma]), function(js) tryCatch(unlist(jsonlite::fromJSON(js)), error = function(e) numeric(0)))
    ak <- unique(unlist(lapply(pq, names)))
    if (length(ak) >= 1L) {
      q_mat <- matrix(0.0, nrow = nrow(pass_df), ncol = max(2L, length(ak)), dimnames = list(common_ids, if (length(ak) >= 2L) ak else c(ak, "Ancestry_K2")))
      for (ri in seq_along(pq)) if (length(pq[[ri]]) > 0L) q_mat[ri, names(pq[[ri]])] <- as.numeric(pq[[ri]])
    }
  }
  if (is.null(q_mat)) q_mat <- matrix(c(rep(1.0, nrow(pass_df)), rep(0.0, nrow(pass_df))), ncol = 2L, dimnames = list(common_ids, c("Cluster_1", "Cluster_2")))
  congr_df <- .read_csv_opt(file.path(geno_dir, "genomic_multimodal_congruence_summary.csv"))
  if (is.null(congr_df)) congr_df <- data.frame(comparison = character(0), mantel_r = numeric(0), mantel_p = numeric(0))
  tri_df <- .read_csv_opt(file.path(geno_dir, "hybrid_index_q12_triangle.csv"))
  fb_df <- .read_csv_opt(file.path(geno_dir, "introgressive_fbranch_summary.csv"))
  gdi_df <- .read_csv_opt(file.path(geno_dir, "coalescent_gdi_delimitation.csv"))
  feems_df <- .read_csv_opt(file.path(geno_dir, "feems_migration_edges.csv"))
  land_df <- .read_csv_opt(file.path(geno_dir, "landscape_mmrr_feems_summary.csv"))
  coanc_df <- .read_csv_opt(file.path(geno_dir, "coancestry_matrix_finerad.csv"))
  pub_conc <- .read_csv_opt(file.path(geno_dir, "public_backbone_concordance.csv"))
  pub_plac <- .read_csv_opt(file.path(geno_dir, "public_organellar_placement.csv"))
  render_fig06a_genomic_pcoa_tree_png(fig_a, pass_df, assign_df[ma, , drop = FALSE], q_mat, eig_pct, tr_ml, congr_df, db_path, run_id, focal_taxon = focal_taxon, intraspecific_mode = is_intra)
  render_fig06b_reticulation_gdi_png(fig_b, tri_df, fb_df, gdi_df, feems_df, land_df, organellar_placement_df = pub_plac, focal_taxon = focal_taxon, intraspecific_mode = is_intra, coanc_df = coanc_df)
  render_fig06c_cytonuclear_paralog_cytotype_png(fig_c, rep_dir, geno_dir, assign_df, pub_concordance_df = pub_conc, organellar_placement_df = pub_plac, db_path = db_path)
  invisible(TRUE)
}

.regen_step07 <- function(tables_dir, rep_dir, fig_dir, focal_taxon) {
  tq_df <- .read_csv_opt(file.path(tables_dir, "triage_queue.csv"))
  if (is.null(tq_df) || nrow(tq_df) == 0L) return(invisible(FALSE))
  full_df <- .read_csv_opt(file.path(tables_dir, "triage_queue_complex_full.csv"))
  plot_df <- if (!is.null(full_df) && nrow(full_df) > 0L) full_df else tq_df
  cda_sum <- file.path(rep_dir, "manova_group_significance.csv")
  render_step07a_integrative_synthesis_png(df = plot_df, out_plot_path = file.path(fig_dir, "fig07a_integrative_taxonomic_synthesis.png"), cda_summary = if (file.exists(cda_sum)) cda_sum else NULL, focal_taxon = focal_taxon, render_fig07c = FALSE)
  render_step07c_curation_type_audit_png(df = plot_df, figures_dir = fig_dir, focal_taxon = focal_taxon)
  comp_df <- .read_csv_opt(file.path(rep_dir, "empirical_taxon_complexes.csv"))
  aff_raw <- .read_csv_opt(file.path(rep_dir, "pairwise_taxon_affinity_matrix.csv"))
  out_07b <- file.path(fig_dir, "fig07b_taxon_complex_delimitation_network.png")
  if (!is.null(comp_df) && nrow(comp_df) >= 2L && !is.null(aff_raw) && nrow(aff_raw) >= 2L) {
    rn <- as.character(aff_raw[[1L]])
    am <- as.matrix(aff_raw[, -1L, drop = FALSE]); storage.mode(am) <- "double"; rownames(am) <- rn
    render_step07b_complex_network_png(complexes_df = comp_df, affinity_mat = am, out_complex_path = out_07b, voucher_df = plot_df)
  } else {
    c_lbl <- if (nzchar(focal_taxon)) focal_taxon else as.character(tq_df$species_standardized[1L])
    render_step07b_complex_network_png(complexes_df = data.frame(species_standardized = c_lbl, consensus_complex_id = 1L, n_vouchers = nrow(tq_df), stringsAsFactors = FALSE), affinity_mat = matrix(1.0, 1L, 1L, dimnames = list(c_lbl, c_lbl)), out_complex_path = out_07b, voucher_df = tq_df)
  }
  out_html <- file.path(rep_dir, "Triage_Dashboard_Interactive.html")
  opts_h <- list(output_html = out_html, output_report = file.path(rep_dir, "Taxonomic_Revision_Summary.md"), gmm_bic_csv = file.path(tables_dir, "gmm_bic_model_selection.csv"))
  generate_interactive_triage_html(tq_df, out_html, focal_taxon = focal_taxon, opts = opts_h)
  invisible(TRUE)
}

main_regen <- function(args = commandArgs(trailingOnly = TRUE)) {
  opts <- .parse_regen_args(args)
  if (identical(opts$mode, "followup_ranges")) {
    source("plantmatics/figures/synth_plates/step07_delimited_range_maps.R")
    main_delimited_range_maps(c("--stage-dir", opts$stage_dir))
    return(invisible(TRUE))
  }
  if (identical(opts$mode, "novel_taxa")) {
    source("plantmatics/figures/synth_plates/step07_novel_taxa_figures.R")
    nd <- opts$stage_dir
    m_df <- .read_csv_opt(file.path(nd, "_inputs", "master_with_novel.csv"))
    v_df <- .read_csv_opt(file.path(nd, "Novel_Taxa_Voucher_Details.csv"))
    s_df <- .read_csv_opt(file.path(nd, "Novel_Taxa_Consensus_Summary.csv"))
    if (!is.null(m_df) && !is.null(v_df) && !is.null(s_df) && nrow(s_df) > 0L) {
      nov_c <- unique(as.character(v_df$catalogNumber))
      ref_df <- m_df[!(as.character(m_df$catalogNumber) %in% nov_c), , drop = FALSE]
      render_novel_taxa_consensus_plate_png(ref_df, v_df, s_df, out_png = file.path(nd, "Figure_Novel_Taxa_Consensus_Evaluation.png"))
    }
    return(invisible(TRUE))
  }
  sdir <- opts$stage_dir
  tdir <- file.path(sdir, "data", "tables"); rdir <- file.path(sdir, "outputs", "reports")
  fdir <- file.path(sdir, "outputs", "figures"); gdir <- file.path(sdir, "outputs", "genomics"); xdir <- file.path(sdir, "outputs", "rasters")
  dir.create(fdir, recursive = TRUE, showWarnings = FALSE)
  tasks <- list(
    function() .regen_step03(tdir, fdir),
    function() .regen_step04(tdir, rdir, fdir),
    function() .regen_step05(tdir, rdir, xdir, fdir, opts$focal_taxon, opts$intraspecific),
    function() .regen_step06(rdir, gdir, tdir, fdir, opts$db, opts$run_id, opts$focal_taxon, opts$intraspecific),
    function() .regen_step07(tdir, rdir, fdir, opts$focal_taxon)
  )
  nw <- if (exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(5L, length(tasks)) else 1L
  if (nw >= 2L && exists("plantmatics_par_lapply", mode = "function")) {
    res <- plantmatics_par_lapply(tasks, function(fn) tryCatch({ fn(); "ok" }, error = function(e) paste0("ERR: ", conditionMessage(e))), mc.cores = nw, mc.preschedule = FALSE)
  } else {
    res <- lapply(tasks, function(fn) tryCatch({ fn(); "ok" }, error = function(e) paste0("ERR: ", conditionMessage(e))))
  }
  errs <- Filter(function(x) is.character(x) && grepl("^ERR:", x), res)
  if (length(errs) > 0L) {
    for (er in errs) message("[Regen Stage Error] ", er)
    if (identical(Sys.getenv("PLANTMATICS_WARM_R_WORKER", unset = ""), "1")) {
      stop(paste(errs, collapse = "; "))
    }
    quit(save = "no", status = 1L)
  }
  invisible(TRUE)
}

if (sys.nframe() == 0L) main_regen()
