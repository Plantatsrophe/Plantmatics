# ==============================================================================
# Module: scripts/analysis/step06_sampling_gap_utils.R
# Project: Plantmatics | Affiliation: UNC-Chapel Hill Herbarium (NCU)
# Purpose: Monograph-wide destructive-sampling and sequencing prioritization
#   across all under-sequenced species (n_nextRAD < 3) and Stage 6 candidate
#   lineages while excluding empirically sequenced and BioSample-linked vouchers.
# ==============================================================================

if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)

.empty_sampling_gap_df_r <- function() {
  data.frame(
    catalogNumber = character(0), species_standardized = character(0),
    candidate_lineage = character(0), lineage_recommended_rank = character(0),
    determiner_tier = character(0), year = integer(0), institutionCode = character(0),
    stateProvince = character(0), ecoregion_l3 = character(0),
    decimalLatitude = numeric(0), decimalLongitude = numeric(0),
    blade_cie_a_delta = numeric(0), existing_nextrad_n = integer(0),
    priority_score = numeric(0), sampling_rationale = character(0),
    stringsAsFactors = FALSE
  )
}

.gap_safe_bool_r <- function(x, n) {
  if (is.null(x) || length(x) == 0L) return(rep(FALSE, n))
  if (is.logical(x)) return(!is.na(x) & x)
  if (is.numeric(x) || is.integer(x)) return(!is.na(x) & x != 0)
  tolower(trimws(as.character(x))) %in% c("1", "true", "t", "yes", "y")
}

.gap_chr_col_r <- function(df, cols, default = "") {
  n <- nrow(df)
  out <- rep(default, n)
  for (cn in cols) {
    if (!(cn %in% names(df))) next
    v <- trimws(ifelse(is.na(df[[cn]]), "", as.character(df[[cn]])))
    fill <- (!nzchar(out) | out == default) & nzchar(v) & !(toupper(v) %in% c("NA", "NAN", "NULL", "NONE"))
    if (any(fill)) out[fill] <- v[fill]
  }
  out
}

build_genomic_sampling_gap_recommendations <- function(
  v_df,
  assign_df = data.frame(),
  sql_morph_df = data.frame(),
  focal_std = "",
  active_taxa = character(0),
  biosample_cats = character(0),
  target_nextrad_n = 3L,
  max_per_group = 6L,
  lineage_vec = NULL,
  diag_df = NULL
) {
  if (!is.data.frame(v_df) || nrow(v_df) == 0L || !("catalogNumber" %in% names(v_df))) {
    return(.empty_sampling_gap_df_r())
  }
  n <- nrow(v_df)
  cat_v <- trimws(as.character(v_df$catalogNumber))
  sp_v <- .gap_chr_col_r(v_df, c("species_standardized", "scientificName"), default = trimws(as.character(focal_std)))
  det_v <- .gap_chr_col_r(v_df, c("determiner_tier"), default = "Tier_2_Silver")
  inst_v <- .gap_chr_col_r(v_df, c("institutionCode"), default = "NCU")
  st_v <- .gap_chr_col_r(v_df, c("stateProvince"), default = "")
  eco_v <- .gap_chr_col_r(v_df, c("ecoregion_l3_code", "epa_ecoregion_l3", "NA_L3CODE", "stateProvince"), default = "Unmapped")
  yr_v <- if ("year" %in% names(v_df)) suppressWarnings(as.integer(v_df$year)) else rep(NA_integer_, n)
  if ("eventDate" %in% names(v_df)) {
    ev_yr <- suppressWarnings(as.integer(substr(trimws(as.character(v_df$eventDate)), 1L, 4L)))
    yr_v <- ifelse(is.na(yr_v) & is.finite(ev_yr) & ev_yr >= 1800L & ev_yr <= 2100L, ev_yr, yr_v)
  }
  lat_v <- if ("decimalLatitude" %in% names(v_df)) suppressWarnings(as.numeric(v_df$decimalLatitude)) else rep(NA_real_, n)
  lon_v <- if ("decimalLongitude" %in% names(v_df)) suppressWarnings(as.numeric(v_df$decimalLongitude)) else rep(NA_real_, n)
  is_cent <- if ("is_centroid_or_inst_coord" %in% names(v_df)) .gap_safe_bool_r(v_df$is_centroid_or_inst_coord, n) else rep(FALSE, n)
  is_open <- if ("is_open_or_hybrid_concept" %in% names(v_df)) .gap_safe_bool_r(v_df$is_open_or_hybrid_concept, n) else rep(FALSE, n)
  unc_v <- if ("coordinateUncertainty" %in% names(v_df)) suppressWarnings(as.numeric(v_df$coordinateUncertainty)) else if ("coordinateUncertaintyInMeters" %in% names(v_df)) suppressWarnings(as.numeric(v_df$coordinateUncertaintyInMeters)) else rep(NA_real_, n)
  ok_unc <- is.na(unc_v) | !is.finite(unc_v) | unc_v <= 10000.0

  # Count existing empirical nextRAD/ddRAD/HiFi samples per species and gather all already-sequenced catalogNumbers
  seq_cats <- unique(toupper(trimws(as.character(biosample_cats[!is.na(biosample_cats) & nzchar(trimws(as.character(biosample_cats)))]))))
  emp_n_by_sp <- integer(0)
  if (is.data.frame(assign_df) && nrow(assign_df) > 0L) {
    if ("catalogNumber" %in% names(assign_df)) {
      ac <- toupper(trimws(as.character(assign_df$catalogNumber)))
      seq_cats <- unique(c(seq_cats, ac[!is.na(ac) & nzchar(ac)]))
    }
    mp_a <- if ("marker_platform" %in% names(assign_df)) tolower(trimws(as.character(assign_df$marker_platform))) else rep("nextrad", nrow(assign_df))
    qc_a <- if ("geno_quality_pass" %in% names(assign_df)) .gap_safe_bool_r(assign_df$geno_quality_pass, nrow(assign_df)) else rep(TRUE, nrow(assign_df))
    sp_a <- if ("species_standardized" %in% names(assign_df)) tolower(trimws(as.character(assign_df$species_standardized))) else rep("", nrow(assign_df))
    emp_mask <- qc_a & !(mp_a %in% c("hybseq_targetcapture", "sanger_barcode")) & nzchar(sp_a)
    if (any(emp_mask)) {
      tb <- table(sp_a[emp_mask])
      emp_n_by_sp <- stats::setNames(as.integer(tb), names(tb))
    }
  }
  if ("geno_linkage_tier" %in% names(v_df)) {
    gt_v <- trimws(as.character(v_df$geno_linkage_tier))
    seq_cats <- unique(c(seq_cats, toupper(cat_v[gt_v %in% c("G1_Direct_Voucher", "G1_Exsiccatae_Isoduplicate")])))
  }

  # Resolve target species/lineage groups needing destructive sampling
  lin_v <- if (!is.null(lineage_vec) && length(lineage_vec) == n) trimws(ifelse(is.na(lineage_vec), "", as.character(lineage_vec))) else .gap_chr_col_r(v_df, c("candidate_lineage", "ecotype_regime"), default = "")
  rank_v <- rep("", n)
  if (is.data.frame(diag_df) && nrow(diag_df) > 0L && all(c("candidate_lineage", "recommended_rank") %in% names(diag_df))) {
    rmap <- stats::setNames(as.character(diag_df$recommended_rank), as.character(diag_df$candidate_lineage))
    hit_r <- nzchar(lin_v) & (lin_v %in% names(rmap))
    rank_v[hit_r] <- unname(rmap[lin_v[hit_r]])
  } else if ("lineage_recommended_rank" %in% names(v_df)) {
    rank_v <- .gap_chr_col_r(v_df, c("lineage_recommended_rank"), default = "")
  }
  abst_v <- if ("tier0_abstention_flag" %in% names(v_df)) .gap_safe_bool_r(v_df$tier0_abstention_flag, n) else rep(FALSE, n)

  sp_lo <- tolower(sp_v)
  emp_n_row <- ifelse(sp_lo %in% names(emp_n_by_sp), unname(emp_n_by_sp[sp_lo]), 0L)
  foc_lo <- tolower(trimws(as.character(focal_std)))
  in_scope <- if (nzchar(foc_lo)) (sp_lo == foc_lo) else if (length(active_taxa) > 0L) (sp_lo %in% tolower(active_taxa)) else nzchar(sp_v)
  needs_dna <- (emp_n_row < as.integer(target_nextrad_n)) | abst_v |
    (rank_v %in% c("Distinct_Species_Candidate", "Formal_Subspecies_or_Variety", "Ecotype_Pending_Genomics", "Allopatric_Disjunct_Lineage (Morphologically_Overlapping)", "Recognize_Valid_Variety"))
  ok_v <- in_scope & needs_dna & nzchar(cat_v) & !(toupper(cat_v) %in% seq_cats) &
    (det_v %in% c("Tier_1_Gold", "Tier_2_Silver")) & (is.na(yr_v) | yr_v >= 1995L) & !is_cent & ok_unc & !is_open
  if (!any(ok_v)) return(.empty_sampling_gap_df_r())

  idx_ok <- which(ok_v)
  b_del <- if ("blade_cie_a_delta" %in% names(v_df)) suppressWarnings(as.numeric(v_df$blade_cie_a_delta[idx_ok])) else rep(NA_real_, length(idx_ok))
  if (is.data.frame(sql_morph_df) && nrow(sql_morph_df) > 0L && all(c("catalogNumber", "blade_cie_a_delta") %in% names(sql_morph_df))) {
    mm <- match(cat_v[idx_ok], trimws(as.character(sql_morph_df$catalogNumber)))
    fill_b <- !is.finite(b_del) & !is.na(mm)
    if (any(fill_b)) b_del[fill_b] <- suppressWarnings(as.numeric(sql_morph_df$blade_cie_a_delta[mm[fill_b]]))
  }
  b_pen <- ifelse(is.finite(b_del), 0.5 * abs(b_del), 0.0)
  inst_bonus <- ifelse(toupper(inst_v[idx_ok]) == "NCU", 2.0, ifelse(toupper(inst_v[idx_ok]) %in% c("DUKE", "NCU", "NCSC", "GA", "USCH", "CLEMS", "TENN", "VPI"), 1.0, 0.0))
  urg_bonus <- ifelse(rank_v[idx_ok] %in% c("Distinct_Species_Candidate", "Formal_Subspecies_or_Variety", "Recognize_Valid_Variety"), 6.0,
                      ifelse(rank_v[idx_ok] %in% c("Ecotype_Pending_Genomics", "Allopatric_Disjunct_Lineage (Morphologically_Overlapping)"), 4.0,
                             ifelse(abst_v[idx_ok], 3.0, 0.0)))
  base_sc <- ifelse(det_v[idx_ok] == "Tier_1_Gold", 10.0, 4.0) + inst_bonus + urg_bonus + pmax(0.0, ifelse(is.na(yr_v[idx_ok]), 2000.0, as.numeric(yr_v[idx_ok])) - 1995.0) - b_pen

  rat_v <- ifelse(nzchar(rank_v[idx_ok]), paste0("Stage6_", rank_v[idx_ok]),
                  ifelse(abst_v[idx_ok], "Tier0_Sensu_Lato_DNA_Required",
                         sprintf("UnderSequenced_n_nextRAD_%d_lt_%d", emp_n_row[idx_ok], as.integer(target_nextrad_n))))
  cand_df <- data.frame(
    catalogNumber = cat_v[idx_ok], species_standardized = sp_v[idx_ok],
    candidate_lineage = ifelse(nzchar(lin_v[idx_ok]), lin_v[idx_ok], sp_v[idx_ok]),
    lineage_recommended_rank = rank_v[idx_ok], determiner_tier = det_v[idx_ok],
    year = yr_v[idx_ok], institutionCode = inst_v[idx_ok], stateProvince = st_v[idx_ok],
    ecoregion_l3 = eco_v[idx_ok], decimalLatitude = lat_v[idx_ok], decimalLongitude = lon_v[idx_ok],
    blade_cie_a_delta = ifelse(is.finite(b_del), round(b_del, 3), NA_real_),
    existing_nextrad_n = as.integer(emp_n_row[idx_ok]),
    priority_score = round(base_sc, 2), sampling_rationale = rat_v, stringsAsFactors = FALSE
  )
  cand_df <- cand_df[!duplicated(cand_df$catalogNumber), , drop = FALSE]
  grp_key <- paste(cand_df$species_standardized, cand_df$candidate_lineage, sep = "||")
  out_list <- list()
  for (gk in sort(unique(grp_key))) {
    sub <- cand_df[grp_key == gk, , drop = FALSE]
    sub <- sub[order(-sub$priority_score, sub$catalogNumber), , drop = FALSE]
    # Award +3.0 ecoregion dispersion bonus to the top sheet in each distinct EPA Level III ecoregion
    first_eco <- !duplicated(sub$ecoregion_l3)
    sub$priority_score[first_eco] <- round(sub$priority_score[first_eco] + 3.0, 2)
    sub <- sub[order(-sub$priority_score, sub$catalogNumber), , drop = FALSE]
    if (nrow(sub) > as.integer(max_per_group)) sub <- sub[seq_len(as.integer(max_per_group)), , drop = FALSE]
    out_list[[length(out_list) + 1L]] <- sub
  }
  res <- do.call(rbind, out_list)
  rownames(res) <- NULL
  res[order(-res$priority_score, res$species_standardized, res$catalogNumber), , drop = FALSE]
}
