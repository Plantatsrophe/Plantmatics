#!/usr/bin/env Rscript
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# Script: plantmatics/synthesis/discovery/step07_lineage_diagnosability.R
# Stage 06 Supervised Candidate-Lineage Diagnosability, Pairwise Niche/Barrier
# Equivalence, Dichotomous Key Character Table, and Basionym Adjudication Engine.

suppressPackageStartupMessages(for (pkg in c("MASS", "ggplot2", "optparse")) if (requireNamespace(pkg, quietly = TRUE)) library(pkg, character.only = TRUE))

.s06d_dirs <- unique(c("plantmatics/synthesis/discovery", dirname(c(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), unlist(lapply(sys.frames(), function(fr) fr$ofile))))))
if (!exists("pm_source", mode = "function") && file.exists("plantmatics/core/r_bridge/pm_source.R")) source("plantmatics/core/r_bridge/pm_source.R")
.src_s06d <- function(rel, sym = NULL) {
  if (!is.null(sym) && exists(sym, mode = "function")) return(invisible(TRUE))
  if (exists("pm_source", mode = "function")) return(pm_source(basename(rel), guard_syms = if (is.null(sym)) character(0) else sym, self_dirs = .s06d_dirs))
  if (exists("plantmatics_source_once", mode = "function")) return(plantmatics_source_once(rel, sym, self_dirs = .s06d_dirs))
  for (p in unique(c(rel, file.path(.s06d_dirs, basename(rel))))) if (!is.na(p) && nzchar(p) && file.exists(p)) { source(p); return(invisible(TRUE)) }
  invisible(FALSE)
}
.src_s06d("core/db_utils.R", "plantmatics_par_lapply")
.src_s06d("figures/theme_plantmatics_pub.R", "save_packera_png_300")
.src_s06d("analysis/step05_habitat_text_utils.R", "classify_habitat_text_class_vec")
.src_s06d("analysis/step07_conformal_cline_utils.R", "compute_mondrian_conformal_separation_r")
.src_s06d("analysis/step07_diagnosability_key_utils.R", "build_stage06_diagnosability_keys")
.src_s06d("analysis/step07_dual_stream_gate_utils.R", "apply_stage06_dual_stream_lineage_gate_r")
.src_s06d("analysis/step07_morph_diagnosability_utils.R", "filter_intraspecific_gdi_vec_r")
.src_s06d("figures/step07_diagnosability_figures.R", "render_lineage_diagnosability_png")
.src_s06d("figures/step07_diagnosability_single_fig.R", "render_single_lineage_diagnosability_png")
.src_s06d("analysis/step07_infraspecific_pu_utils.R", "build_concept_pu_partition")
.src_s06d("analysis/step07_historical_infraspecific_audit.R", "evaluate_single_historical_concept_r")
.src_s06d("analysis/step07_fsus_key_bridge.R", "build_validated_varietal_dichotomous_key_md_fsus")
.src_s06d("analysis/step07_infraspecific_unify_utils.R", "run_stage06b_historical_resurrection")
.src_s06d("figures/step07_infraspecific_figures.R", "render_infraspecific_resurrection_png")
.src_s06d("analysis/step06_sampling_gap_utils.R", "build_genomic_sampling_gap_recommendations")

.write_csv_atomic_s06d <- function(df_obj, path_out) {
  if (exists("write_packera_csv_atomic", mode = "function")) return(write_packera_csv_atomic(df_obj, path_out, use_dt = FALSE, na = ""))
  dir.create(dirname(path_out), recursive = TRUE, showWarnings = FALSE); tmp_p <- paste0(path_out, ".", Sys.getpid(), ".tmp")
  utils::write.csv(df_obj, file = tmp_p, row.names = FALSE, na = ""); file.rename(tmp_p, path_out)
}

parse_stage06_diag_args <- function(args = commandArgs(trailingOnly = TRUE)) {
  if (!requireNamespace("optparse", quietly = TRUE)) stop("optparse package is required for step07_lineage_diagnosability.R")
  mo <- optparse::make_option
  opts <- optparse::parse_args(optparse::OptionParser(option_list = list(
    mo("--source-run", type = "character", default = ""), mo("--run-dir", type = "character", default = ""),
    mo("--run-id", type = "character", default = ""), mo("--focal-taxon", type = "character", default = ""),
    mo("--demo", action = "store_true", default = FALSE)
  )), args = args)
  names(opts) <- gsub("-", "_", names(opts)); opts
}

resolve_source_run_dir <- function(src_tok) {
  clean <- trimws(as.character(src_tok))
  for (c_p in c(clean, file.path("runs", clean), sub("^runs/", "", clean))) if (nzchar(c_p) && dir.exists(c_p) && file.exists(file.path(c_p, "data", "tables", "triage_queue.csv"))) return(normalizePath(c_p, mustWork = TRUE))
  stop(sprintf("Stage 06 could not locate Stage 03 source run tables for --source-run='%s'", clean))
}

adjudicate_lineage_ranks <- function(df, lin_res, oof_res, pair_df, key_df, focal_taxon, sep_axes_res = NULL) {
  valid_lin <- lin_res$valid_lineages
  ss_lin <- lin_res$ss_lineage
  ax_sel <- if (is.list(sep_axes_res) && length(sep_axes_res$axes) >= 1L) sep_axes_res$axes else character(0)
  ax1 <- if (length(ax_sel) >= 1L) ax_sel[1L] else ""
  ax2 <- if (length(ax_sel) >= 2L) ax_sel[2L] else ""
  if (length(valid_lin) < 2L) {
    return(data.frame(
      candidate_lineage = if (length(valid_lin) == 1L) valid_lin[1L] else gsub("[[:space:]]+", "_", focal_taxon),
      n_plants = nrow(df), n_gold_silver = nrow(df),
      global_oof_morph_accuracy = NA_real_, oof_morph_recall = NA_real_,
      reproductive_oof_morph_accuracy = NA_real_, reproductive_oof_recall = NA_real_,
      conformal_singleton_sep_rate = NA_real_, zj_multivar_tol_sep = NA_real_,
      morph_deme_perm_p = NA_real_, non_clinal_step_p = NA_real_, partial_lineage_eta2 = NA_real_,
      passes_conformal_diagnosability = FALSE,
      has_non_overlapping_key_trait = FALSE, median_soil_sand_pct = NA_real_, median_soil_ph = NA_real_,
      median_lithic_outcrop_index = NA_real_, elevation_q10_q50_q90_m = NA_character_,
      sgmc_dominant_lithology = NA_character_, sgmc_lithology_purity_pct = NA_real_,
      top_sep_axis1_name = ax1, top_sep_axis1_median = NA_real_,
      top_sep_axis2_name = ax2, top_sep_axis2_median = NA_real_, min_d_edaph_vs_others = 1.0, min_gap_km_vs_others = 0.0,
      median_coalescent_gdi = NA_real_, n_habitat_text_classified = 0L,
      dominant_habitat_text_class = "Unrecorded", habitat_text_corroboration_pct = NA_real_,
      available_basionym = focal_taxon, recommended_rank = "Uniform_Single_Species", stringsAsFactors = FALSE
    ))
  }
  tier_v <- if ("determiner_tier" %in% names(df)) .nz_s06d(df$determiner_tier) else rep("", nrow(df))
  sand_v <- if ("fine_soil_sand" %in% names(df)) suppressWarnings(as.numeric(df$fine_soil_sand)) else rep(NA_real_, nrow(df))
  ph_v <- if ("fine_soil_ph" %in% names(df)) suppressWarnings(as.numeric(df$fine_soil_ph)) else rep(NA_real_, nrow(df))
  lith_v <- if ("lithic_outcrop_index" %in% names(df)) suppressWarnings(as.numeric(df$lithic_outcrop_index)) else rep(NA_real_, nrow(df))
  elev_v <- if ("elevation_m" %in% names(df)) suppressWarnings(as.numeric(df$elevation_m)) else if ("elevation" %in% names(df)) suppressWarnings(as.numeric(df$elevation)) else rep(NA_real_, nrow(df))
  sgmc_v <- if ("sgmc_lithology_class" %in% names(df)) .nz_s06d(df$sgmc_lithology_class) else rep("", nrow(df))
  ax1_v <- if (nzchar(ax1) && (ax1 %in% names(df))) suppressWarnings(as.numeric(df[[ax1]])) else rep(NA_real_, nrow(df))
  ax2_v <- if (nzchar(ax2) && (ax2 %in% names(df))) suppressWarnings(as.numeric(df[[ax2]])) else rep(NA_real_, nrow(df))
  gdi_v <- if (exists("filter_intraspecific_gdi_vec_r", mode = "function")) filter_intraspecific_gdi_vec_r(df, lin_res$lineage, focal_taxon) else if ("coalescent_gdi" %in% names(df)) suppressWarnings(as.numeric(df$coalescent_gdi)) else rep(NA_real_, nrow(df))
  is_type_v <- if ("is_type_specimen" %in% names(df)) (!is.na(df$is_type_specimen) & as.logical(df$is_type_specimen)) else rep(FALSE, nrow(df))
  typ_bas_v <- if ("typified_basionym" %in% names(df)) .nz_s06d(df$typified_basionym) else rep("", nrow(df))
  nt_bas_v <- if ("nearest_type_niche_basionym" %in% names(df)) .nz_s06d(df$nearest_type_niche_basionym) else rep("", nrow(df))
  nt_bz_v <- if ("nearest_type_basionym_edaphic_z" %in% names(df)) suppressWarnings(as.numeric(df$nearest_type_basionym_edaphic_z)) else rep(NA_real_, nrow(df))
  ht_v <- if ("habitat_text_class" %in% names(df)) .nz_s06d(df$habitat_text_class) else if (exists("parse_herbarium_habitat_text", mode = "function")) .nz_s06d(parse_herbarium_habitat_text(df)) else rep("Unrecorded", nrow(df))

  lat_v <- if ("decimalLatitude" %in% names(df)) suppressWarnings(as.numeric(df$decimalLatitude)) else rep(NA_real_, nrow(df))
  lon_v <- if ("decimalLongitude" %in% names(df)) suppressWarnings(as.numeric(df$decimalLongitude)) else rep(NA_real_, nrow(df))
  cs_v <- if ("concept_synonymy_status" %in% names(df)) tolower(.nz_s06d(df$concept_synonymy_status)) else rep("", nrow(df))
  bt_v <- if ("basionym_synonymy_type" %in% names(df)) tolower(.nz_s06d(df$basionym_synonymy_type)) else rep("", nrow(df))
  hom_mask <- (cs_v == "homotypic_synonym") | (bt_v == "homotypic") | (!is.na(lin_res$lineage) & lin_res$lineage == ss_lin & is_type_v & !grepl("heterotypic", cs_v))
  hom_bas_lo <- unique(tolower(c(focal_taxon, typ_bas_v[hom_mask & nzchar(typ_bas_v)])))
  bas_by_lin <- stats::setNames(rep("", length(valid_lin)), valid_lin); claimed_bas <- character(0)
  if (nzchar(ss_lin) && ss_lin %in% valid_lin) bas_by_lin[ss_lin] <- paste0(focal_taxon, " (sensu stricto locus classicus)")
  p1_c <- list()
  for (g in setdiff(valid_lin, ss_lin)) {
    ig <- which(!is.na(lin_res$lineage) & lin_res$lineage == g)
    th <- typ_bas_v[ig][is_type_v[ig] & nzchar(typ_bas_v[ig]) & !(tolower(typ_bas_v[ig]) %in% hom_bas_lo)]
    if (length(th) > 0L) for (b in names(tb <- table(th))) p1_c[[length(p1_c) + 1L]] <- list(g = g, b = b, n = as.integer(tb[[b]]))
  }
  if (length(p1_c) > 0L) for (it in p1_c[order(-vapply(p1_c, `[[`, integer(1L), "n"))]) {
    if (!nzchar(bas_by_lin[it$g]) && !(tolower(it$b) %in% claimed_bas)) { bas_by_lin[it$g] <- it$b; claimed_bas <- c(claimed_bas, tolower(it$b)) }
  }
  p2_c <- list()
  for (g in setdiff(valid_lin, ss_lin)) {
    if (nzchar(bas_by_lin[g]) || grepl("Disjunct", g, ignore.case = TRUE)) next
    ig <- which(!is.na(lin_res$lineage) & lin_res$lineage == g); ig_ll <- ig[is.finite(lat_v[ig]) & is.finite(lon_v[ig])]
    ok_n <- ig[nzchar(nt_bas_v[ig]) & is.finite(nt_bz_v[ig]) & nt_bz_v[ig] <= 2.5 & !(tolower(nt_bas_v[ig]) %in% c(hom_bas_lo, claimed_bas))]
    for (b in names(tb <- table(nt_bas_v[ok_n]))) {
      if (as.integer(tb[[b]]) < 3L) next
      tb_ll <- which(is_type_v & tolower(typ_bas_v) == tolower(b) & is.finite(lat_v) & is.finite(lon_v))
      if (length(tb_ll) > 0L && length(ig_ll) > 0L) {
        rad <- pi / 180.0; dl <- outer(lat_v[ig_ll] * rad, lat_v[tb_ll] * rad, "-"); dn <- outer(lon_v[ig_ll] * rad, lon_v[tb_ll] * rad, "-")
        ah <- sin(dl / 2)^2 + outer(cos(lat_v[ig_ll] * rad), cos(lat_v[tb_ll] * rad), "*") * sin(dn / 2)^2
        if (min(6371.0 * 2.0 * asin(pmin(1.0, sqrt(pmax(0.0, ah))))) > 400.0) next
      }
      p2_c[[length(p2_c) + 1L]] <- list(g = g, b = b, n = as.integer(tb[[b]]), z = stats::median(nt_bz_v[ok_n[nt_bas_v[ok_n] == b]]))
    }
  }
  if (length(p2_c) > 0L) for (it in p2_c[order(vapply(p2_c, `[[`, numeric(1L), "z"), -vapply(p2_c, `[[`, integer(1L), "n"))]) {
    if (!nzchar(bas_by_lin[it$g]) && !(tolower(it$b) %in% claimed_bas)) { bas_by_lin[it$g] <- it$b; claimed_bas <- c(claimed_bas, tolower(it$b)) }
  }
  bas_by_lin[!nzchar(bas_by_lin)] <- "None_Matched (Untypified_Lineage)"

  req_k_n <- if (nrow(df) >= 50L) 10L else 4L
  key_ok_n <- if ("min_group_n" %in% names(key_df)) (suppressWarnings(as.integer(key_df$min_group_n)) >= req_k_n) else rep(TRUE, nrow(key_df))
  any_iqr_key <- nrow(key_df) > 0L && any((key_df$has_non_overlapping_iqr %in% TRUE) & key_ok_n)
  has_pair_col <- nrow(key_df) > 0L && ("non_overlapping_pairs" %in% names(key_df))
  iqr_rows_ok <- if (has_pair_col) which((key_df$has_non_overlapping_iqr %in% TRUE) & key_ok_n & nzchar(.nz_s06d(key_df$non_overlapping_pairs))) else integer(0)
  iqr_pair_toks <- if (length(iqr_rows_ok) > 0L) unique(unlist(strsplit(.nz_s06d(key_df$non_overlapping_pairs[iqr_rows_ok]), ";", fixed = TRUE))) else character(0)
  K_lin <- max(2L, length(valid_lin))
  oof_acc_all <- if (!is.null(oof_res$global_oof_acc)) suppressWarnings(as.numeric(oof_res$global_oof_acc)) else NA_real_
  above_chance_morph <- is.finite(oof_acc_all) && (oof_acc_all >= max(0.50, (1.0 / K_lin) + 0.15))
  mod_morph_ok <- is.finite(oof_acc_all) && (oof_acc_all >= max(0.45, (1.0 / K_lin) + 0.15))
  ss_ht_rec <- if (nzchar(ss_lin)) { h_ss <- ht_v[!is.na(lin_res$lineage) & lin_res$lineage == ss_lin]; h_ss[nzchar(h_ss) & !(h_ss %in% c("Unrecorded", "Unclassified"))] } else character(0)
  ss_dom_ht <- if (length(ss_ht_rec) > 0L) names(sort(table(ss_ht_rec), decreasing = TRUE))[1L] else "Unclassified"
  spec_ht_set <- c("Granitic_Flatrock", "Serpentine_Ultramafic", "Calcareous_Glade", "Shale_Siliceous_Barren", "Coastal_Plain_Sand", "Prairie_Savanna")
  rows_out <- list()
  for (g in valid_lin) {
    idx <- which(!is.na(lin_res$lineage) & lin_res$lineage == g)
    n_gs <- sum(tier_v[idx] %in% c("Tier_0_Type", "Tier_1_Gold", "Tier_2_Silver") | is_type_v[idx])
    rep_rec_g <- if (!is.null(oof_res$repro_recall_by_lin) && (g %in% names(oof_res$repro_recall_by_lin))) as.numeric(oof_res$repro_recall_by_lin[g]) else NA_real_
    rep_acc_all <- if (!is.null(oof_res$repro_oof_acc)) as.numeric(oof_res$repro_oof_acc) else NA_real_
    has_iqr_g <- if (!has_pair_col) any_iqr_key else if (g == ss_lin) any(vapply(iqr_pair_toks, function(tk) g %in% strsplit(tk, "||", fixed = TRUE)[[1L]], logical(1L))) else (nzchar(ss_lin) && any(c(paste0(g, "||", ss_lin), paste0(ss_lin, "||", g)) %in% iqr_pair_toks))
    pw_sub <- if (nrow(pair_df) > 0L) pair_df[pair_df$lineage_a == g | pair_df$lineage_b == g, , drop = FALSE] else data.frame()
    cg <- extract_lineage_conformal_gate_metrics_r(g, ss_lin, oof_res, pw_sub, above_chance_morph)
    rec_g <- cg$rec_g; min_de <- if (nrow(pw_sub) > 0L && any(is.finite(pw_sub$d_edaph))) min(pw_sub$d_edaph, na.rm = TRUE) else NA_real_
    min_gap <- if (nrow(pw_sub) > 0L && any(is.finite(pw_sub$min_interlineage_gap_km))) min(pw_sub$min_interlineage_gap_km, na.rm = TRUE) else 0.0
    has_pheno_bar <- nrow(pw_sub) > 0L && all(c("delta_hopkins_doy_days", "pheno_deme_perm_p") %in% names(pw_sub)) && any(is.finite(pw_sub$delta_hopkins_doy_days) & pw_sub$delta_hopkins_doy_days >= 12.0 & is.finite(pw_sub$pheno_deme_perm_p) & pw_sub$pheno_deme_perm_p < 0.05)
    med_gdi <- if (any(is.finite(gdi_v[idx]))) stats::median(gdi_v[idx], na.rm = TRUE) else NA_real_
    gdi_cls_g <- if ("gdi_classification" %in% names(df)) .nz_s06d(df$gdi_classification[idx]) else character(0)
    is_bud_g <- length(gdi_cls_g) > 0L && any(grepl("Budding_or_Bottleneck", gdi_cls_g))
    bas_lbl <- bas_by_lin[[g]]
    ht_g <- ht_v[idx]; ht_rec <- ht_g[nzchar(ht_g) & !(ht_g %in% c("Unrecorded", "Unclassified"))]
    dom_raw <- if (length(ht_rec) > 0L) names(sort(table(ht_rec), decreasing = TRUE))[1L] else "Unclassified"
    n_dom_ht <- if (length(ht_rec) > 0L) sum(ht_rec == dom_raw) else 0L
    dom_ht <- if (n_dom_ht >= 3L && (n_dom_ht / max(1L, length(idx))) >= 0.20) dom_raw else if (length(ht_rec) > 0L) "Insufficient_Habitat_Text" else "Unclassified"
    ht_pct <- if (dom_ht != "Unclassified" && dom_ht != "Insufficient_Habitat_Text") round(100.0 * n_dom_ht / length(ht_rec), 1) else NA_real_
    has_contrast_ht <- (dom_ht %in% spec_ht_set) && (dom_ht != ss_dom_ht) && (length(ht_rec) >= 5L) && is.finite(ht_pct) && (ht_pct >= 50.0)
    is_morph_fb <- grepl("^Morphotype_K[0-9]+", g)
    has_allo_col <- nrow(pw_sub) > 0L && ("is_verified_biological_allopatry" %in% names(pw_sub))
    is_ver_allo <- if (has_allo_col) any(pw_sub$is_verified_biological_allopatry %in% TRUE) else (is.finite(min_gap) && min_gap >= 200.0)
    has_geo_bar <- if (has_allo_col) is_ver_allo else (is.finite(min_gap) && min_gap >= 150.0)
    # Locked Decision 2: collector habitat_text_class NEVER promotes taxonomic rank; requires blind organismal barrier
    has_non_morph_bar <- (is.finite(min_de) && min_de < 0.45) || has_geo_bar || has_pheno_bar || (is.finite(med_gdi) && med_gdi >= 0.20)
    has_eco_corrob <- (mod_morph_ok && is.finite(rec_g) && rec_g >= 0.50) || has_pheno_bar || (is.finite(med_gdi) && med_gdi >= 0.20)
    eco_geo_ok <- has_non_morph_bar || (!is_morph_fb && !is.finite(min_de) && min_gap == 0.0)
    sp_gdi_ok <- (is.finite(med_gdi) && med_gdi >= 0.50 && !is_bud_g) || (is_bud_g && has_non_morph_bar)

    rank_call <- if (g == ss_lin) "Sensu_Stricto_Typical_Lineage" else if (sp_gdi_ok && cg$pass_sp) "Distinct_Species_Candidate" else if ((!is_morph_fb || has_non_morph_bar) && cg$pass_var && eco_geo_ok) "Formal_Subspecies_or_Variety" else if (is_ver_allo) "Allopatric_Disjunct_Lineage (Morphologically_Overlapping)" else if (is.finite(min_de) && min_de < 0.45 && has_eco_corrob) "Ecotype_Pending_Genomics" else "Continuous_Intraspecific_Variant"

    el_g <- elev_v[idx][is.finite(elev_v[idx])]
    el_q_str <- if (length(el_g) > 0L) paste(round(as.numeric(stats::quantile(el_g, c(0.10, 0.50, 0.90), names = FALSE))), collapse = " / ") else NA_character_
    sg_g <- sgmc_v[idx]; sg_g <- sg_g[nzchar(sg_g) & !(tolower(sg_g) %in% c("unknown", "unknown_lithology", "na"))]
    dom_sg <- if (length(sg_g) > 0L) names(sort(table(sg_g), decreasing = TRUE))[1L] else NA_character_
    sg_pur <- if (length(sg_g) > 0L) round(100.0 * sum(sg_g == dom_sg) / length(sg_g), 1) else NA_real_
    rows_out[[length(rows_out) + 1L]] <- data.frame(
      candidate_lineage = g, n_plants = length(idx), n_gold_silver = n_gs, global_oof_morph_accuracy = round(oof_res$global_oof_acc, 4),
      oof_morph_recall = round(rec_g, 4), reproductive_oof_morph_accuracy = if (is.finite(rep_acc_all)) round(rep_acc_all, 4) else NA_real_,
      reproductive_oof_recall = if (is.finite(rep_rec_g)) round(rep_rec_g, 4) else NA_real_,
      conformal_singleton_sep_rate = if (is.finite(cg$sing_g)) round(cg$sing_g, 4) else NA_real_, conformal_singleton_sep_rate_a20 = if (is.finite(cg$sing_a20)) round(cg$sing_a20, 4) else NA_real_,
      zj_tol_sep_50 = if (is.finite(cg$zj50)) round(cg$zj50, 4) else NA_real_, zj_multivar_tol_sep = if (is.finite(cg$zj75)) round(cg$zj75, 4) else NA_real_,
      morph_deme_perm_p = if (is.finite(cg$dm_p)) round(cg$dm_p, 4) else NA_real_, non_clinal_step_p = if (is.finite(cg$cl_p)) round(cg$cl_p, 4) else NA_real_,
      partial_lineage_eta2 = if (is.finite(cg$cl_e)) round(cg$cl_e, 4) else NA_real_, passes_conformal_diagnosability = cg$pass_var,
      has_non_overlapping_key_trait = has_iqr_g, median_soil_sand_pct = if (any(is.finite(sand_v[idx]))) round(stats::median(sand_v[idx], na.rm = TRUE), 1) else NA_real_,
      median_soil_ph = if (any(is.finite(ph_v[idx]))) round(stats::median(ph_v[idx], na.rm = TRUE), 2) else NA_real_,
      median_lithic_outcrop_index = if (any(is.finite(lith_v[idx]))) round(stats::median(lith_v[idx], na.rm = TRUE), 4) else NA_real_,
      elevation_q10_q50_q90_m = el_q_str, sgmc_dominant_lithology = dom_sg, sgmc_lithology_purity_pct = sg_pur,
      top_sep_axis1_name = ax1, top_sep_axis1_median = if (any(is.finite(ax1_v[idx]))) round(stats::median(ax1_v[idx], na.rm = TRUE), 3) else NA_real_,
      top_sep_axis2_name = ax2, top_sep_axis2_median = if (any(is.finite(ax2_v[idx]))) round(stats::median(ax2_v[idx], na.rm = TRUE), 3) else NA_real_,
      min_d_edaph_vs_others = if (is.finite(min_de)) round(min_de, 3) else NA_real_, min_gap_km_vs_others = if (is.finite(min_gap)) round(min_gap, 1) else 0.0,
      median_coalescent_gdi = if (is.finite(med_gdi)) round(med_gdi, 4) else NA_real_, n_habitat_text_classified = as.integer(length(ht_rec)),
      dominant_habitat_text_class = dom_ht, habitat_text_corroboration_pct = ht_pct, available_basionym = bas_lbl, recommended_rank = rank_call, stringsAsFactors = FALSE
    )
  }
  do.call(rbind, rows_out)
}

center_stage06_photometry_by_institution <- function(df, cols = c("phyllary_tip_melanism_l", "phyllary_tip_melanism_a"), min_inst_n = 8L) {
  if (!("institutionCode" %in% names(df))) return(df)
  inst_v <- .nz_s06d(df$institutionCode)
  for (cl in intersect(cols, names(df))) {
    v <- suppressWarnings(as.numeric(df[[cl]]))
    ok <- is.finite(v) & nzchar(inst_v)
    if (sum(ok) < 20L) next
    grand_m <- stats::median(v[ok])
    tab_i <- table(inst_v[ok])
    for (ic in names(tab_i[tab_i >= min_inst_n])) {
      idx_i <- which(ok & inst_v == ic); n_i <- length(idx_i)
      v[idx_i] <- round(v[idx_i] - (n_i / (n_i + 10.0)) * (stats::median(v[idx_i]) - grand_m), 4)
    }
    df[[cl]] <- v
  }
  df
}

main_stage06_diagnosability <- function(args = commandArgs(trailingOnly = TRUE)) {
  opts <- parse_stage06_diag_args(args)
  src_dir <- resolve_source_run_dir(opts$source_run)
  out_run_dir <- opts$run_dir
  if (!nzchar(out_run_dir)) stop("--run-dir is required")

  tq_src <- utils::read.csv(file.path(src_dir, "data", "tables", "triage_queue.csv"), stringsAsFactors = FALSE)
  if (!nzchar(trimws(opts$focal_taxon)) && "species_standardized" %in% names(tq_src)) {
    sp_c <- .nz_s06d(tq_src$species_standardized); sp_c <- sp_c[nzchar(sp_c) & tolower(sp_c) != "packera sp. nov."]
    if (length(sp_c) > 0L) opts$focal_taxon <- names(sort(table(sp_c), decreasing = TRUE))[1L]
  }
  if (!nzchar(trimws(opts$focal_taxon))) opts$focal_taxon <- "Packera_Focal_Taxon"
  mc_path <- file.path(src_dir, "data", "tables", "multimodal_conflict_flags.csv")
  mf_path <- file.path(src_dir, "data", "tables", "morphometric_flags.csv")
  mc_df <- if (file.exists(mc_path)) utils::read.csv(mc_path, stringsAsFactors = FALSE) else data.frame()
  mf_df <- if (file.exists(mf_path)) utils::read.csv(mf_path, stringsAsFactors = FALSE) else data.frame()

  key_join <- function(d) paste(as.character(d$catalogNumber), ifelse(is.na(d$plant_individual_id), "0", as.character(d$plant_individual_id)), sep = "||")
  merged <- tq_src
  merged$._key <- key_join(merged)
  for (aux in list(mc_df, mf_df)) {
    if (nrow(aux) > 0L && "catalogNumber" %in% names(aux)) {
      if (!("plant_individual_id" %in% names(aux))) aux$plant_individual_id <- 0L
      aux$._key <- key_join(aux); aux <- aux[!duplicated(aux$._key), , drop = FALSE]
      m_idx <- match(merged$._key, aux$._key)
      if (any(is.na(m_idx))) {
        fb_m <- match(as.character(merged$catalogNumber), as.character(aux$catalogNumber))
        m_idx[is.na(m_idx)] <- fb_m[is.na(m_idx)]
      }
      for (cl in setdiff(names(aux), c("._key", "catalogNumber", "plant_individual_id"))) {
        vals <- aux[[cl]][m_idx]
        if (!(cl %in% names(merged))) { merged[[cl]] <- vals; next }
        cur <- merged[[cl]]
        miss <- if (is.character(cur)) (is.na(cur) | !nzchar(trimws(cur))) else is.na(cur)
        if (any(miss & !is.na(vals))) {
          if (is.character(cur) != is.character(vals)) merged[[cl]][miss & !is.na(vals)] <- as.character(vals[miss & !is.na(vals)])
          else merged[[cl]][miss & !is.na(vals)] <- vals[miss & !is.na(vals)]
        }
      }
    }
  }

  s4_sibling_mc <- file.path(dirname(src_dir), "04_spatial_thin_field_audit", "data", "tables", "multimodal_conflict_flags.csv")
  merged <- hydrate_ecotypes_from_stage4(merged, s4_sibling_mc)
  if (!exists("run_stage06_cytogeography_gigas_screen_r", mode = "function") && file.exists("plantmatics/synthesis/genomic_cyto/step07_cytogeography_gigas_utils.R")) source("plantmatics/synthesis/genomic_cyto/step07_cytogeography_gigas_utils.R")
  if (exists("run_stage06_cytogeography_gigas_screen_r", mode = "function") && !isTRUE(opts$demo)) merged <- tryCatch(run_stage06_cytogeography_gigas_screen_r(merged, opts$focal_taxon, out_reports = file.path(out_run_dir, "outputs", "reports")), error = function(e) merged)
  if (!exists("reconcile_post_join_stream_a_r", mode = "function") && file.exists("plantmatics/synthesis/triage/step07_stream_a_reconcile_utils.R")) source("plantmatics/synthesis/triage/step07_stream_a_reconcile_utils.R")
  if (exists("reconcile_post_join_stream_a_r", mode = "function")) merged <- tryCatch(reconcile_post_join_stream_a_r(merged, min_n = 5L, B = 59L, seed = 42L), error = function(e) merged)
  if (!("log1p_capitulum_count" %in% names(merged)) && any(c("capitula_count", "total_capitula") %in% names(merged))) {
    cc_v <- suppressWarnings(as.numeric(merged[[if ("capitula_count" %in% names(merged)) "capitula_count" else "total_capitula"]]))
    merged$log1p_capitulum_count <- ifelse(is.finite(cc_v) & cc_v >= 1, round(log1p(cc_v), 5), NA_real_)
  }
  lin_res <- assign_stage06_candidate_lineages(merged, min_n = 5L)
  ds_gate <- if (exists("apply_stage06_dual_stream_lineage_gate_r", mode = "function")) {
    apply_stage06_dual_stream_lineage_gate_r(merged, lin_res, min_n = 5L, seed = 42L)
  } else list(lin_res = lin_res, gate_res = list(gate_status = "Unimodal_Single_Regime", corroborating_barriers = "None", stream_b_ecotype_k = 1L))
  lin_res <- ds_gate$lin_res
  merged$ecotype_biological_gate_status <- rep(ds_gate$gate_res$gate_status, nrow(merged))
  if (exists("run_stage06_cross_modal_stream_a_gdi_r", mode = "function")) {
    merged <- run_stage06_cross_modal_stream_a_gdi_r(merged, lin_res$lineage, opts$focal_taxon, src_dir, file.path(out_run_dir, "outputs", "reports"), demo = isTRUE(opts$demo))
  }
  morph_cols <- select_stage06_morph_features(merged, lineage_vec = lin_res$lineage)
  oof_res <- run_candidate_lineage_oof_cda(merged, lin_res$lineage, morph_cols)
  merged <- center_stage06_photometry_by_institution(merged)
  pair_df <- if (isTRUE(oof_res$available)) augment_pairwise_niche_and_pheno(merged, lin_res$lineage, oof_res$pair_df) else data.frame()
  key_df <- build_dichotomous_key_table(merged, lin_res$lineage)
  sep_axes_res <- select_stage06_separating_eco_axes(merged, lin_res$lineage, key_df = key_df)
  diag_df <- adjudicate_lineage_ranks(merged, lin_res, oof_res, pair_df, key_df, opts$focal_taxon, sep_axes_res = sep_axes_res)
  if (exists("apply_stage4_persistence_and_stage5_badge_r", mode = "function")) {
    diag_df <- apply_stage4_persistence_and_stage5_badge_r(diag_df, merged, src_dir, lin_vec = lin_res$lineage)
  }
  if (exists("attach_stage06_dual_stream_columns_r", mode = "function")) {
    diag_df <- attach_stage06_dual_stream_columns_r(diag_df, merged, ds_gate$gate_res, pair_df = pair_df)
  }
  out_tables <- file.path(out_run_dir, "data", "tables")
  out_reports <- file.path(out_run_dir, "outputs", "reports")
  out_figs <- file.path(out_run_dir, "outputs", "figures")
  s6b_det <- data.frame()
  if (exists("run_stage06b_historical_resurrection", mode = "function") && !isTRUE(opts$demo)) {
    s6b_out <- run_stage06b_historical_resurrection(merged, lin_res, diag_df, opts$focal_taxon, out_reports, out_figs)
    diag_df <- s6b_out$diag_6a
    if (is.data.frame(s6b_out$det_df)) s6b_det <- s6b_out$det_df
  }

  rank_map <- stats::setNames(diag_df$recommended_rank, diag_df$candidate_lineage)
  bas_map <- stats::setNames(diag_df$available_basionym, diag_df$candidate_lineage)
  eff_lin <- if (exists("assign_state_gated_projected_lineages_r", mode = "function")) assign_state_gated_projected_lineages_r(merged, lin_res$lineage, oof_res$oof_pred, oof_res$oof_prob_mat) else ifelse(!is.na(lin_res$lineage), lin_res$lineage, ifelse(!is.na(oof_res$oof_pred), paste0("Projected_", oof_res$oof_pred), "Unassigned"))
  base_lin <- sub("^Projected_", "", eff_lin)

  tq_out <- tq_src
  tq_out$candidate_lineage <- eff_lin
  tq_out$lineage_oof_morph_prob <- round(oof_res$oof_prob, 4)
  tq_out$lineage_recommended_rank <- ifelse(base_lin %in% names(rank_map), rank_map[base_lin], "")
  tq_out$lineage_available_basionym <- ifelse(base_lin %in% names(bas_map), bas_map[base_lin], "")
  tq_out$annotation_target_taxon <- rep("", nrow(tq_out))
  tq_out$annotation_tier <- rep("", nrow(tq_out))
  tq_out$annotation_posterior_prob <- rep(NA_real_, nrow(tq_out))
  is_untyp_6a <- (tq_out$lineage_recommended_rank %in% c("Distinct_Species_Candidate", "Formal_Subspecies_or_Variety")) &
    grepl("Untypified_Lineage|None_Matched", tq_out$lineage_available_basionym, ignore.case = TRUE) &
    is.finite(tq_out$lineage_oof_morph_prob) & (tq_out$lineage_oof_morph_prob >= 0.90)
  if (any(is_untyp_6a)) {
    tq_out$annotation_target_taxon[is_untyp_6a] <- sprintf("%s [untypified segregate: %s, ined.]", opts$focal_taxon, base_lin[is_untyp_6a])
    tq_out$annotation_tier[is_untyp_6a] <- "Stage6A_Untypified_Segregate_Candidate"
    tq_out$annotation_posterior_prob[is_untyp_6a] <- tq_out$lineage_oof_morph_prob[is_untyp_6a]
  }
  if (nrow(s6b_det) > 0L && "catalogNumber" %in% names(tq_out)) {
    m_det <- match(key_join(tq_out), key_join(s6b_det)); hit_d <- which(!is.na(m_det))
    if (length(hit_d) > 0L) {
      di <- m_det[hit_d]
      tq_out$recommended_determination[hit_d] <- as.character(s6b_det$recommended_infraspecific_taxon[di])
      tq_out$annotation_target_taxon[hit_d] <- as.character(s6b_det$recommended_infraspecific_taxon[di])
      tq_out$annotation_tier[hit_d] <- "High_Confidence_Annotation_Reassign"
      tq_out$annotation_posterior_prob[hit_d] <- as.numeric(s6b_det$posterior_prob[di])
    }
  }

  .write_csv_atomic_s06d(tq_out, file.path(out_tables, "triage_queue.csv"))
  .write_csv_atomic_s06d(diag_df, file.path(out_reports, "candidate_lineage_diagnosability.csv"))
  .write_csv_atomic_s06d(pair_df, file.path(out_reports, "candidate_lineage_pairwise_tests.csv"))
  .write_csv_atomic_s06d(key_df, file.path(out_reports, "dichotomous_key_character_table.csv"))
  .write_csv_atomic_s06d(diag_df[, c("candidate_lineage", "n_plants", "available_basionym", "recommended_rank"), drop = FALSE],
                         file.path(out_reports, "candidate_lineage_basionym_audit.csv"))
  if (exists("maybe_write_stage6a_fsus_key_r", mode = "function") && !isTRUE(opts$demo)) maybe_write_stage6a_fsus_key_r(tq_out, diag_df, opts$focal_taxon, out_reports)
  if (exists("build_genomic_sampling_gap_recommendations", mode = "function")) { s6_gap <- build_genomic_sampling_gap_recommendations(merged, focal_std = opts$focal_taxon, lineage_vec = lin_res$lineage, diag_df = diag_df); if (nrow(s6_gap) > 0L) .write_csv_atomic_s06d(s6_gap, file.path(out_reports, "stage06_genomic_sampling_gap_recommendations.csv")) }

  # Mirror Stage 3 summary tables and record Stage 6 pairwise D_edaph + OOF morph accuracy for cross-stage table
  for (fn_cp in c("gmm_bayes_factors_summary.csv", "gmm_bic_model_selection.csv")) {
    src_f <- file.path(src_dir, "outputs", "reports", fn_cp)
    if (file.exists(src_f)) file.copy(src_f, file.path(out_reports, fn_cp), overwrite = TRUE)
  }
  min_pw_de <- if (nrow(pair_df) > 0L && any(is.finite(pair_df$d_edaph))) min(pair_df$d_edaph, na.rm = TRUE) else NA_real_
  .write_csv_atomic_s06d(
    data.frame(Taxon1 = opts$focal_taxon, Taxon2 = opts$focal_taxon,
               Spatial_Block_CV_Acc = round(oof_res$global_oof_acc, 4), D_edaph = min_pw_de, stringsAsFactors = FALSE),
    file.path(out_reports, "multimodal_spatial_rf_summary.csv")
  )

  slug <- gsub("[^A-Za-z0-9]+", "_", trimws(opts$focal_taxon))
  render_lineage_diagnosability_png(merged, lin_res$lineage, oof_res, key_df, opts$focal_taxon,
                                    file.path(out_figs, sprintf("Figure_Lineage_Diagnosability_%s.png", slug)),
                                    sep_axes_res = sep_axes_res, src_dir = src_dir)
  message(sprintf("[Stage 06 Diagnosability] Evaluated %d candidate lineages (global OOF morph acc = %s).",
                  lin_res$n_lineages, ifelse(is.finite(oof_res$global_oof_acc), sprintf("%.4f", oof_res$global_oof_acc), "NA")))
}

if (sys.nframe() == 0L) {
  main_stage06_diagnosability()
}

