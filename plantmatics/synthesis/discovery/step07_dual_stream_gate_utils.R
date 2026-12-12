#!/usr/bin/env Rscript
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/synthesis/discovery/step07_dual_stream_gate_utils.R
# Project: Plantmatics Species Delimitation & Morphometrics Pipeline (NCU)
# Description:
#   Stage 6 Unified 3-Modality Cross-Modal Gate, Scale-Free Pairwise Biological
#   Allopatry Bridge, and Confirmatory Cross-Modal Stream A Coalescent gdi:
#   - Any exploratory Stream B partition (`Ecotype_*`, `Morphotype_K*`, or
#     `Geno_Cluster_*`) requires >= 1 blind independent barrier from another
#     modality (or verified Biological Allopatry) for formal taxonomic rank
#     promotion; uncorroborated single-modality splits stay G = 1 taxonomically
#     as `Facultative_Edaphic_Breadth_or_Plasticity` (Eco),
#     `Polymorphic_or_Plastic_Morphotype` (Morph), or
#     `Neutral_Population_Structure_Pending_Phenotype` (Geno; Sukumaran &
#     Knowles 2017).
#   - Collector `habitat_text_class` is strictly EXCLUDED from taxonomic rank
#     promotion and reported solely as `substrate_label_corroboration_p`.
#   Pure POSIX ERE compliant (zero Perl escapes).
# ==============================================================================

if (!exists("evaluate_biological_allopatry_barrier_r", mode = "function")) {
  if (exists("plantmatics_source_once", mode = "function")) {
    plantmatics_source_once("plantmatics/ecology/niche_and_sdm/step05_allopatry_barrier_test.R", "evaluate_biological_allopatry_barrier_r", optional = TRUE)
  } else if (file.exists("plantmatics/ecology/niche_and_sdm/step05_allopatry_barrier_test.R")) {
    source("plantmatics/ecology/niche_and_sdm/step05_allopatry_barrier_test.R")
  }
}

if (!exists("clean_nonempty_chr_r", mode = "function") && file.exists("plantmatics/core/r_bridge/db_r_common_utils.R")) source("plantmatics/core/r_bridge/db_r_common_utils.R")
.s06_ds_nz <- function(x) clean_nonempty_chr_r(x)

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

.s06_ds_check_morph_barrier <- function(df, ev, K, seed = 42L) {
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
        if (morph_acc >= chance_thr && is.finite(morph_p) && morph_p < 0.05) pass_morph <- TRUE
      }
    }
  }
  list(pass = pass_morph, acc = morph_acc, p = morph_p)
}

.s06_ds_check_pheno_barrier <- function(df, ev, vg, K, seed = 42L) {
  max_dd <- NA_real_; min_pp <- NA_real_; pass_pheno <- FALSE; n <- nrow(df)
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
  }
  list(pass = pass_pheno, max_dd = max_dd, min_pp = min_pp)
}

.s06_ds_check_cyto_barrier <- function(df, ev, vg, K) {
  if (!("voucher_ploidy_level" %in% names(df))) return(FALSE)
  pv <- suppressWarnings(as.integer(df$voucher_ploidy_level))
  pl_sets <- lapply(vg, function(g) unique(pv[!is.na(ev) & ev == g & is.finite(pv)]))
  for (a in seq_len(K - 1L)) for (b in seq.int(a + 1L, K)) {
    if (length(pl_sets[[a]]) >= 1L && length(pl_sets[[b]]) >= 1L && length(intersect(pl_sets[[a]], pl_sets[[b]])) == 0L) return(TRUE)
  }
  FALSE
}

.s06_ds_check_geno_barrier <- function(df, ev, vg) {
  max_gdi <- NA_real_; pass_geno <- FALSE
  gdi_col <- if ("geno_stream_a_gdi" %in% names(df) && any(is.finite(suppressWarnings(as.numeric(df$geno_stream_a_gdi))))) "geno_stream_a_gdi" else if ("coalescent_gdi" %in% names(df)) "coalescent_gdi" else ""
  if (!nzchar(gdi_col)) return(list(pass = FALSE, max_gdi = NA_real_))
  focal_sp <- if ("species_standardized" %in% names(df)) { sp <- .s06_ds_nz(df$species_standardized); sp <- sp[nzchar(sp)]; if (length(sp) > 0L) names(sort(table(sp), decreasing = TRUE))[1L] else "" } else ""
  gv_gdi <- if (identical(gdi_col, "coalescent_gdi") && exists("filter_intraspecific_gdi_vec_r", mode = "function") && nzchar(focal_sp)) {
    filter_intraspecific_gdi_vec_r(df, ev, focal_sp)
  } else suppressWarnings(as.numeric(df[[gdi_col]]))
  n_seq_grps <- 0L
  for (g in vg) {
    gg <- gv_gdi[!is.na(ev) & ev == g & is.finite(gv_gdi)]
    if (length(gg) >= 2L) {
      n_seq_grps <- n_seq_grps + 1L
      mg <- stats::median(gg)
      if (!is.finite(max_gdi) || mg > max_gdi) max_gdi <- mg
    }
  }
  if (n_seq_grps >= 2L && is.finite(max_gdi) && max_gdi >= 0.20) pass_geno <- TRUE
  list(pass = pass_geno, max_gdi = max_gdi)
}

.s06_ds_check_eco_allo_barrier <- function(df, ev, vg, K) {
  min_de <- NA_real_; pass_eco <- FALSE; pass_allo <- FALSE
  edaph_cols <- intersect(c("outcrop_ler_10km", "ssurgo_disk_outcrop_prob", "lithic_outcrop_index", "dtb_abs_cm_250m", "sedimentary_thickness_m", "fine_bedrock_depth_cm", "topo_tpi_100m", "topo_tpi_1000m", "fine_soil_sand", "fine_soil_ph", "wetland_seepage_index", "soil_ca_mg_molar_ratio", "soil_ultramafic_ni_cr_index"), names(df))
  if (length(edaph_cols) >= 2L && exists(".schoener_d_2d", mode = "function")) {
    M_ed <- as.matrix(sapply(edaph_cols, function(cl) suppressWarnings(as.numeric(df[[cl]]))))
    ed_ok <- if ("is_edaphic_eligible_coord" %in% names(df)) (!is.na(df$is_edaphic_eligible_coord) & as.logical(df$is_edaphic_eligible_coord)) else rep(TRUE, nrow(df))
    ev_ed <- ifelse(ed_ok, ev, NA_character_)
    for (a in seq_len(K - 1L)) for (b in seq.int(a + 1L, K)) {
      de <- tryCatch(.schoener_d_2d(M_ed, ev_ed, vg[a], vg[b]), error = function(e) NA_real_)
      if (is.finite(de) && (!is.finite(min_de) || de < min_de)) min_de <- de
      if (is.finite(de) && de < 0.45) pass_eco <- TRUE
    }
  }
  if (all(c("decimalLatitude", "decimalLongitude") %in% names(df)) && exists("evaluate_biological_allopatry_barrier_r", mode = "function")) {
    lat <- suppressWarnings(as.numeric(df$decimalLatitude)); lon <- suppressWarnings(as.numeric(df$decimalLongitude))
    focal_sp <- if ("species_standardized" %in% names(df)) { sp <- .s06_ds_nz(df$species_standardized); sp <- sp[nzchar(sp)]; if (length(sp) > 0L) names(sort(table(sp), decreasing = TRUE))[1L] else "" } else ""
    for (a in seq_len(K - 1L)) for (b in seq.int(a + 1L, K)) {
      ia <- which(!is.na(ev) & ev == vg[a] & is.finite(lat) & is.finite(lon))
      ib <- which(!is.na(ev) & ev == vg[b] & is.finite(lat) & is.finite(lon))
      if (length(ia) >= 3L && length(ib) >= 3L) {
        ar <- tryCatch(evaluate_biological_allopatry_barrier_r(cbind(lon[ia], lat[ia]), cbind(lon[ib], lat[ib]), focal_taxon = focal_sp), error = function(e) NULL)
        if (!is.null(ar) && isTRUE(ar$is_verified_biological_allopatry)) pass_allo <- TRUE
      }
    }
  }
  list(pass_eco = pass_eco, pass_allo = pass_allo, min_d_edaph = min_de)
}

evaluate_cross_modal_stream_b_gate_r <- function(df, cand_vec, origin_modality = "eco", min_n = 5L, seed = 42L) {
  orig <- tolower(trimws(as.character(origin_modality)))
  ev <- ifelse(!is.na(cand_vec) & nzchar(.s06_ds_nz(cand_vec)), as.character(cand_vec), NA_character_)
  tb <- table(ev[!is.na(ev)])
  vg <- names(tb[tb >= as.integer(min_n)])
  K <- length(vg)
  sub_p <- .compute_habitat_text_substrate_p(df, ev)
  fail_lbl <- if (orig == "morph") "Polymorphic_or_Plastic_Morphotype" else if (orig == "geno") "Neutral_Population_Structure_Pending_Phenotype" else "Facultative_Edaphic_Breadth_or_Plasticity"
  if (K < 2L) {
    return(list(
      passes_organismal_gate = FALSE, gate_status = "Unimodal_Single_Regime",
      corroborating_barriers = "None", substrate_label_corroboration_p = sub_p,
      morph_oof_acc = NA_real_, morph_perm_p = NA_real_, max_pheno_shift_days = NA_real_,
      pheno_perm_p = NA_real_, has_cytotype_barrier = FALSE, max_gdi = NA_real_, min_d_edaph = NA_real_
    ))
  }
  ev[!(ev %in% vg)] <- NA_character_
  barriers <- character(0)
  m_res <- if (orig != "morph") .s06_ds_check_morph_barrier(df, ev, K, seed = seed) else list(pass = FALSE, acc = NA_real_, p = NA_real_)
  if (isTRUE(m_res$pass)) barriers <- c(barriers, "Morphology")
  p_res <- .s06_ds_check_pheno_barrier(df, ev, vg, K, seed = seed)
  if (isTRUE(p_res$pass)) barriers <- c(barriers, "Phenology")
  pass_cyto <- .s06_ds_check_cyto_barrier(df, ev, vg, K)
  if (isTRUE(pass_cyto)) barriers <- c(barriers, "Cytotype")
  g_res <- if (orig != "geno") .s06_ds_check_geno_barrier(df, ev, vg) else list(pass = FALSE, max_gdi = NA_real_)
  if (isTRUE(g_res$pass)) barriers <- c(barriers, "Genomics")
  e_res <- if (orig != "eco") .s06_ds_check_eco_allo_barrier(df, ev, vg, K) else list(pass_eco = FALSE, pass_allo = FALSE, min_d_edaph = NA_real_)
  if (isTRUE(e_res$pass_eco)) barriers <- c(barriers, "Ecology")
  if (isTRUE(e_res$pass_allo)) barriers <- c(barriers, "Biological_Allopatry")

  passed <- length(barriers) >= 1L
  list(
    passes_organismal_gate = passed,
    gate_status = if (passed) "Corroborated_Organismal_Lineage" else fail_lbl,
    corroborating_barriers = if (passed) paste(barriers, collapse = ";") else "None",
    substrate_label_corroboration_p = sub_p,
    morph_oof_acc = if (is.finite(m_res$acc)) round(m_res$acc, 4) else NA_real_,
    morph_perm_p = if (is.finite(m_res$p)) round(m_res$p, 4) else NA_real_,
    max_pheno_shift_days = if (is.finite(p_res$max_dd)) round(p_res$max_dd, 1) else NA_real_,
    pheno_perm_p = if (is.finite(p_res$min_pp)) round(p_res$min_pp, 4) else NA_real_,
    has_cytotype_barrier = pass_cyto,
    max_gdi = if (is.finite(g_res$max_gdi)) round(g_res$max_gdi, 4) else NA_real_,
    min_d_edaph = if (is.finite(e_res$min_d_edaph)) round(e_res$min_d_edaph, 4) else NA_real_
  )
}

evaluate_stream_b_biological_corroboration_r <- function(df, eco_vec, min_n = 5L, seed = 42L) {
  evaluate_cross_modal_stream_b_gate_r(df, eco_vec, origin_modality = "eco", min_n = min_n, seed = seed)
}

apply_stage06_dual_stream_lineage_gate_r <- function(df, lin_res, min_n = 5L, seed = 42L) {
  eco_col <- if ("stream_b_ecotype_regime" %in% names(df) && any(grepl("^Ecotype_", .s06_ds_nz(df$stream_b_ecotype_regime)))) {
    .s06_ds_nz(df$stream_b_ecotype_regime)
  } else if ("ecotype_regime" %in% names(df)) {
    .s06_ds_nz(df$ecotype_regime)
  } else rep("", nrow(df))
  eco_only <- ifelse(grepl("^Ecotype_", eco_col), eco_col, NA_character_)
  n_eco_k <- length(unique(stats::na.omit(eco_only)))
  gate_res <- list(
    passes_organismal_gate = FALSE, gate_status = "Unimodal_Single_Regime",
    corroborating_barriers = "None", substrate_label_corroboration_p = NA_real_,
    stream_b_ecotype_k = max(1L, n_eco_k), morph_stream_b_gate_status = "Not_Applicable",
    geno_stream_b_gate_status = "Not_Applicable"
  )
  cur_lin <- lin_res
  if (n_eco_k >= 2L) {
    sec_v <- if ("biogeographic_sector" %in% names(df)) .s06_ds_nz(df$biogeographic_sector) else rep("", nrow(df))
    cont_m <- !nzchar(sec_v) | (sec_v == "Continuous_Range")
    eco_test <- if (length(unique(stats::na.omit(eco_only[cont_m]))) >= 2L) ifelse(cont_m, eco_only, NA_character_) else eco_only
    eg <- evaluate_cross_modal_stream_b_gate_r(df, eco_test, origin_modality = "eco", min_n = min_n, seed = seed)
    eg$stream_b_ecotype_k <- n_eco_k; eg$morph_stream_b_gate_status <- "Not_Applicable"; eg$geno_stream_b_gate_status <- "Not_Applicable"
    gate_res <- eg
    if (isTRUE(eg$passes_organismal_gate)) {
      message(sprintf("[Stage 06 Dual-Stream Gate] Eco Stream B K=%d CORROBORATED (%s; substrate p=%s).", n_eco_k, eg$corroborating_barriers, ifelse(is.finite(eg$substrate_label_corroboration_p), sprintf("%.4f", eg$substrate_label_corroboration_p), "NA")))
    } else {
      df_no_eco <- df
      df_no_eco$ecotype_regime <- if ("species_standardized" %in% names(df)) as.character(df$species_standardized) else "Single_Species"
      if ("stream_b_ecotype_regime" %in% names(df_no_eco)) df_no_eco$stream_b_ecotype_regime <- NA_character_
      df_no_eco$sensu_stricto_ecotype_regime <- ""
      cur_lin <- assign_stage06_candidate_lineages(df_no_eco, min_n = min_n)
      message(sprintf("[Stage 06 Dual-Stream Gate] Eco Stream B K=%d uncorroborated -> %s (G=%d retained).", n_eco_k, eg$gate_status, cur_lin$n_lineages))
    }
  }

  # Symmetric Cross-Modal Gate for exploratory Morphotype_K* and Geno_Cluster_* candidate partitions
  vl <- as.character(cur_lin$valid_lineages)
  if (length(vl) >= 2L && all(grepl("^Morphotype_K[0-9]+", vl))) {
    mg <- evaluate_cross_modal_stream_b_gate_r(df, cur_lin$lineage, origin_modality = "morph", min_n = min_n, seed = seed + 17L)
    gate_res$morph_stream_b_gate_status <- mg$gate_status
    if (isTRUE(mg$passes_organismal_gate)) {
      if (identical(gate_res$corroborating_barriers, "None")) gate_res$corroborating_barriers <- mg$corroborating_barriers
    } else {
      message(sprintf("[Stage 06 Dual-Stream Gate] Morph Stream B K=%d lacks non-morphological barrier -> %s (collapsed to G=1).", length(vl), mg$gate_status))
      cur_lin <- list(lineage = rep(NA_character_, nrow(df)), valid_lineages = character(0), ss_lineage = "", n_lineages = 1L)
    }
  } else if (length(vl) >= 2L && all(grepl("^Geno_Cluster_[0-9]+", vl))) {
    gg <- evaluate_cross_modal_stream_b_gate_r(df, cur_lin$lineage, origin_modality = "geno", min_n = min_n, seed = seed + 29L)
    gate_res$geno_stream_b_gate_status <- gg$gate_status
    if (isTRUE(gg$passes_organismal_gate)) {
      if (identical(gate_res$corroborating_barriers, "None")) gate_res$corroborating_barriers <- gg$corroborating_barriers
    } else {
      message(sprintf("[Stage 06 Dual-Stream Gate] Geno Stream B K=%d lacks phenotypic/ecological barrier -> %s (collapsed to G=1).", length(vl), gg$gate_status))
      cur_lin <- list(lineage = rep(NA_character_, nrow(df)), valid_lineages = character(0), ss_lineage = "", n_lineages = 1L)
    }
  }
  list(lin_res = cur_lin, gate_res = gate_res)
}

evaluate_pair_allopatry_for_stage06_r <- function(lat_a, lon_a, lat_b, lon_b, focal_taxon = "", tg_vouchers = NULL, bg_quad = NULL, env_a = NULL, env_b = NULL) {
  if (exists("evaluate_biological_allopatry_barrier_r", mode = "function") && length(lat_a) >= 1L && length(lat_b) >= 1L) {
    bg_e <- if (is.list(bg_quad) && is.data.frame(bg_quad$df)) bg_quad$df else NULL
    bg_c <- if (is.list(bg_quad) && !is.null(bg_quad$coords)) bg_quad$coords else if (!is.null(bg_e) && all(c("longitude", "latitude") %in% names(bg_e))) cbind(as.numeric(bg_e$longitude), as.numeric(bg_e$latitude)) else NULL
    ar <- tryCatch(evaluate_biological_allopatry_barrier_r(
      cbind(as.numeric(lon_a), as.numeric(lat_a)), cbind(as.numeric(lon_b), as.numeric(lat_b)),
      focal_taxon = focal_taxon, env_a = env_a, env_b = env_b, bg_coords = bg_c, bg_env = bg_e, target_group_df = tg_vouchers
    ), error = function(e) NULL)
    if (!is.null(ar)) {
      return(list(
        gk = if (is.finite(ar$gap_km)) round(as.numeric(ar$gap_km), 1) else NA_real_,
        bt = if (isTRUE(ar$is_verified_biological_allopatry)) "Verified_Biological_Allopatry" else "Parapatric_or_Mosaic_Contact",
        tg_n = if (is.finite(ar$target_group_n)) as.integer(ar$target_group_n) else 0L,
        tg_p = if (is.finite(ar$target_group_p)) as.numeric(ar$target_group_p) else NA_real_,
        tr_p = if (is.finite(ar$suitability_trough_p)) as.numeric(ar$suitability_trough_p) else NA_real_,
        is_ver = isTRUE(ar$is_verified_biological_allopatry)
      ))
    }
  }
  list(gk = NA_real_, bt = "Unresolved_Contact", tg_n = 0L, tg_p = NA_real_, tr_p = NA_real_, is_ver = FALSE)
}

run_stage06_cross_modal_stream_a_gdi_r <- function(df, lineage_vec, focal_taxon, src_dir, out_reports, demo = FALSE) {
  if (isTRUE(demo) || !nzchar(src_dir) || !dir.exists(src_dir)) return(df)
  vl <- unique(stats::na.omit(lineage_vec))
  if (length(vl) < 2L) return(df)
  ps_cands <- c(file.path(src_dir, "outputs", "genomics_parsed", "parsed_genomic_samples.csv"), file.path(src_dir, "outputs", "reports", "parsed_genomic_samples.csv"))
  dos_cands <- c(file.path(src_dir, "outputs", "genomics_parsed", "allele_dosage_matrix.tsv"), file.path(src_dir, "outputs", "reports", "allele_dosage_matrix.tsv"))
  ps_csv <- ps_cands[file.exists(ps_cands)][1L]; dos_tsv <- dos_cands[file.exists(dos_cands)][1L]
  if (is.na(ps_csv) || is.na(dos_tsv)) return(df)
  ps_df <- tryCatch(utils::read.csv(ps_csv, stringsAsFactors = FALSE), error = function(e) data.frame())
  if (nrow(ps_df) < 4L || !("genetic_sample_id" %in% names(ps_df))) return(df)
  cats_df <- if ("catalogNumber" %in% names(df)) .s06_ds_nz(df$catalogNumber) else character(0)
  cats_ps <- if ("catalogNumber" %in% names(ps_df)) .s06_ds_nz(ps_df$catalogNumber) else rep("", nrow(ps_df))
  mt <- match(cats_ps, cats_df)
  ok_m <- which(!is.na(mt) & nzchar(cats_ps) & !is.na(lineage_vec[mt]))
  if (length(ok_m) < 4L) return(df)
  hyp_df <- data.frame(
    genetic_sample_id = as.character(ps_df$genetic_sample_id[ok_m]),
    hypothesis_family = "stage6_cross_modal_lineage",
    hypothesis_group = as.character(lineage_vec[mt[ok_m]]),
    stringsAsFactors = FALSE
  )
  rep_k <- if ("replicate_pair_id" %in% names(ps_df)) ifelse(nzchar(.s06_ds_nz(ps_df$replicate_pair_id[ok_m])), .s06_ds_nz(ps_df$replicate_pair_id[ok_m]), hyp_df$genetic_sample_id) else hyp_df$genetic_sample_id
  bio_cnt <- tapply(rep_k, hyp_df$hypothesis_group, function(x) length(unique(x)))
  if (sum(bio_cnt >= 2L) < 2L) return(df)

  py_bin <- if (file.exists(".venv/bin/python")) ".venv/bin/python" else Sys.which("python3")
  coal_py <- "plantmatics/genomics/coalescent/step06_coalescent_delimitation.py"
  if (!nzchar(py_bin) || !file.exists(coal_py)) return(df)
  coal_out <- file.path(out_reports, "stage6_stream_a_coalescent")
  dir.create(coal_out, recursive = TRUE, showWarnings = FALSE)
  sa_p <- file.path(coal_out, sprintf("stage6_stream_a_hypotheses_%d.csv", Sys.getpid()))
  utils::write.csv(hyp_df, sa_p, row.names = FALSE)
  on.exit(unlink(sa_p), add = TRUE)
  c_args <- c(shQuote(coal_py), "--genomics-dir", shQuote("data/genomics"), "--out-dir", shQuote(coal_out),
              "--parsed-samples", shQuote(ps_csv), "--dosage-tsv", shQuote(dos_tsv),
              "--focal-taxon", shQuote(focal_taxon), "--intraspecific-mode", "--stream-a-csv", shQuote(sa_p), "--n-boot", "100")
  tryCatch(system2(py_bin, args = c_args, stdout = TRUE, stderr = TRUE), error = function(e) NULL)
  sa_out <- file.path(coal_out, "coalescent_gdi_stream_a.csv")
  if (!file.exists(sa_out)) return(df)
  sa_df <- tryCatch(utils::read.csv(sa_out, stringsAsFactors = FALSE), error = function(e) data.frame())
  if (nrow(sa_df) == 0L || !all(c("taxon", "coalescent_gdi") %in% names(sa_df))) return(df)
  sa_map <- stats::setNames(suppressWarnings(as.numeric(sa_df$coalescent_gdi)), as.character(sa_df$taxon))
  if (!("geno_stream_a_gdi" %in% names(df))) df$geno_stream_a_gdi <- NA_real_
  hit <- !is.na(lineage_vec) & (lineage_vec %in% names(sa_map))
  if (any(hit)) {
    df$geno_stream_a_gdi[hit] <- unname(sa_map[lineage_vec[hit]])
    if (!("coalescent_gdi" %in% names(df))) df$coalescent_gdi <- NA_real_
    miss_g <- hit & !is.finite(suppressWarnings(as.numeric(df$coalescent_gdi)))
    if (any(miss_g)) df$coalescent_gdi[miss_g] <- df$geno_stream_a_gdi[miss_g]
  }
  df
}

attach_stage06_dual_stream_columns_r <- function(diag_df, df, gate_res, pair_df = NULL) {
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
  diag_df$morph_stream_b_gate_status <- rep(if (!is.null(gate_res$morph_stream_b_gate_status)) as.character(gate_res$morph_stream_b_gate_status) else "Not_Applicable", nr)
  diag_df$geno_stream_b_gate_status <- rep(if (!is.null(gate_res$geno_stream_b_gate_status)) as.character(gate_res$geno_stream_b_gate_status) else "Not_Applicable", nr)
  diag_df$organismal_corroborating_barriers <- rep(if (!is.null(gate_res$corroborating_barriers)) as.character(gate_res$corroborating_barriers) else "None", nr)
  diag_df$substrate_label_corroboration_p <- rep(if (!is.null(gate_res$substrate_label_corroboration_p) && is.finite(gate_res$substrate_label_corroboration_p)) round(as.numeric(gate_res$substrate_label_corroboration_p), 4) else NA_real_, nr)
  if (is.data.frame(pair_df) && nrow(pair_df) > 0L && "is_verified_biological_allopatry" %in% names(pair_df)) {
    diag_df$is_verified_biological_allopatry <- vapply(diag_df$candidate_lineage, function(g) {
      sub <- pair_df[pair_df$lineage_a == g | pair_df$lineage_b == g, , drop = FALSE]
      nrow(sub) > 0L && any(sub$is_verified_biological_allopatry %in% TRUE)
    }, logical(1L))
  }
  diag_df
}

apply_stage4_persistence_and_stage5_badge_r <- function(diag_df, df, src_dir, lin_vec = NULL) {
  if (!is.data.frame(diag_df) || nrow(diag_df) == 0L) return(diag_df)
  nr <- nrow(diag_df)
  diag_df$stage4_spatial_persistence <- rep("Stage4_Unavailable", nr)
  diag_df$stage5_gold_concordance_badge <- rep("Stage5_Unavailable", nr)
  if (!nzchar(src_dir)) return(diag_df)
  sp_dir <- dirname(src_dir)
  .read_gmm_stat <- function(st_name) {
    s_dir <- file.path(sp_dir, st_name)
    tq_p <- file.path(s_dir, "data", "tables", "triage_queue.csv")
    bf_p <- file.path(s_dir, "outputs", "reports", "gmm_bayes_factors_summary.csv")
    mc_p <- file.path(s_dir, "data", "tables", "multimodal_conflict_flags.csv")
    n_ot <- if (file.exists(tq_p)) tryCatch(nrow(utils::read.csv(tq_p, stringsAsFactors = FALSE)), error = function(e) 0L) else 0L
    k_opt <- NA_integer_; dbic <- NA_real_; eco_k <- 1L
    if (file.exists(bf_p)) {
      bdf <- tryCatch(utils::read.csv(bf_p, stringsAsFactors = FALSE), error = function(e) data.frame())
      if (nrow(bdf) > 0L) {
        if ("optimal_K_merged" %in% names(bdf)) k_opt <- suppressWarnings(as.integer(bdf$optimal_K_merged[1L]))
        else if ("optimal_K" %in% names(bdf)) k_opt <- suppressWarnings(as.integer(bdf$optimal_K[1L]))
        if ("Two_Delta_BIC" %in% names(bdf)) dbic <- suppressWarnings(max(as.numeric(bdf$Two_Delta_BIC), na.rm = TRUE))
        else if ("two_delta_BIC" %in% names(bdf)) dbic <- suppressWarnings(max(as.numeric(bdf$two_delta_BIC), na.rm = TRUE))
      }
    }
    if (file.exists(mc_p)) {
      mdf <- tryCatch(utils::read.csv(mc_p, stringsAsFactors = FALSE), error = function(e) data.frame())
      if (nrow(mdf) > 0L) {
        ec_c <- if ("stream_b_ecotype_regime" %in% names(mdf)) .s06_ds_nz(mdf$stream_b_ecotype_regime) else if ("ecotype_regime" %in% names(mdf)) .s06_ds_nz(mdf$ecotype_regime) else character(0)
        eco_k <- max(1L, length(unique(ec_c[grepl("^Ecotype_", ec_c)])))
      }
    }
    list(avail = (n_ot > 0L || is.finite(k_opt)), n = n_ot, k = k_opt, dbic = dbic, eco_k = eco_k, tq_p = tq_p)
  }
  s4 <- .read_gmm_stat("04_spatial_thin_field_audit")
  s5 <- .read_gmm_stat("05_monographer_gold_audit")
  s4_cats <- if (s4$avail && file.exists(s4$tq_p)) tryCatch(toupper(.s06_ds_nz(utils::read.csv(s4$tq_p, stringsAsFactors = FALSE)$catalogNumber)), error = function(e) character(0)) else character(0)
  s5_badge <- if (!s5$avail) "Stage5_Unavailable" else if ((is.finite(s5$k) && s5$k >= 2L) || s5$eco_k >= 2L) "Concordant_Gold_Multimodal" else "Gold_Unimodal_GPS_Field_Segregate"
  diag_df$stage5_gold_concordance_badge <- rep(s5_badge, nr)
  if (!s4$avail) return(diag_df)
  pl_v <- if ("voucher_ploidy_level" %in% names(df)) suppressWarnings(as.integer(df$voucher_ploidy_level)) else rep(NA_integer_, nrow(df))
  for (ri in seq_len(nr)) {
    ln_g <- as.character(diag_df$candidate_lineage[ri])
    rk_g <- as.character(diag_df$recommended_rank[ri])
    eco_raw_g <- if (!is.null(lin_vec) && "stream_b_ecotype_regime" %in% names(df)) .s06_ds_nz(df$stream_b_ecotype_regime[!is.na(lin_vec) & lin_vec == ln_g]) else character(0)
    is_eco_lbl <- any(grepl("^Ecotype_", eco_raw_g)) && !grepl("_Disjunct$", ln_g) && (rk_g != "Sensu_Stricto_Typical_Lineage")
    is_expl <- grepl("^(Ecotype_|Morphotype_K[0-9]+)", ln_g) || is_eco_lbl
    gdi_g <- if ("median_coalescent_gdi" %in% names(diag_df)) suppressWarnings(as.numeric(diag_df$median_coalescent_gdi[ri])) else NA_real_
    has_ri <- (is.finite(gdi_g) && gdi_g >= 0.50) || (!is.null(lin_vec) && length(unique(pl_v[!is.na(lin_vec) & lin_vec == ln_g & is.finite(pl_v)])) >= 1L && length(unique(pl_v[is.finite(pl_v)])) >= 2L)
    if (!is_expl || has_ri || s4$n < 30L) {
      diag_df$stage4_spatial_persistence[ri] <- if (!is_expl) "Named_or_Genomic_Lineage" else "Exempt_Small_N_or_RI_Barrier"
      next
    }
    s4_perm_p <- NA_real_
    if (!is.null(lin_vec) && length(s4_cats) >= 12L && "catalogNumber" %in% names(df) && exists("deme_blocked_perm_test_2group_r", mode = "function") && "PC1" %in% names(df)) {
      in4 <- toupper(.s06_ds_nz(df$catalogNumber)) %in% s4_cats & !is.na(lin_vec)
      if (sum(in4 & lin_vec == ln_g) >= 4L && sum(in4 & lin_vec != ln_g) >= 4L) {
        dm4 <- if (exists("build_15km_deme_ids_s07", mode = "function")) build_15km_deme_ids_s07(df[in4, , drop = FALSE]) else paste0("D_", seq_len(sum(in4)))
        s4_perm_p <- tryCatch(deme_blocked_perm_test_2group_r(as.numeric(df$PC1[in4]), as.integer(lin_vec[in4] == ln_g), dm4, n_perm = 99L, seed = 42L + ri), error = function(e) NA_real_)
      }
    }
    persists <- (is.finite(s4$k) && s4$k >= 2L && (!is.finite(s4$dbic) || s4$dbic > 6.0)) || (s4$eco_k >= 2L) || (is.finite(s4_perm_p) && s4_perm_p < 0.05)
    if (persists) {
      diag_df$stage4_spatial_persistence[ri] <- "Passed_Spatial_Persistence"
    } else {
      diag_df$stage4_spatial_persistence[ri] <- "Failed_Spatial_Thinning_Collapse"
      if (rk_g %in% c("Distinct_Species_Candidate", "Formal_Subspecies_or_Variety", "Ecotype_Pending_Genomics")) {
        diag_df$recommended_rank[ri] <- "Clinal_or_Sampling_Density_Artifact"
      }
    }
  }
  diag_df
}
