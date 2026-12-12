# ==============================================================================
# Module: plantmatics/genomics/phylo/step06_sampling_gap_utils.R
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
  eco_v <- .gap_chr_col_r(v_df, c("regional_group", "ecoregion_l3_code", "epa_ecoregion_l3", "NA_L3CODE", "stateProvince"), default = "Unmapped")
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
    (rank_v %in% c("Distinct_Species_Candidate", "Formal_Subspecies_or_Variety", "Ecotype_Pending_Genomics", "Allopatric_Disjunct_Lineage (Morphologically_Overlapping)", "Recognize_Valid_Variety", "Retain_Recognized_Variety", "Retain_Recognized_Variety_Pending_Evidence", "Resurrect_as_Valid_Variety", "Elevate_to_Distinct_Species", "Resurrect_as_Distinct_Species"))
  has_yr_col <- ("year" %in% names(v_df)) || ("eventDate" %in% names(v_df))
  has_geo_col <- ("decimalLatitude" %in% names(v_df)) && ("decimalLongitude" %in% names(v_df))
  ok_yr <- if (has_yr_col) (!is.na(yr_v) & yr_v >= 1995L) else rep(TRUE, n)
  med_lon <- if (has_geo_col && any(is.finite(lon_v))) stats::median(lon_v[is.finite(lon_v)], na.rm = TRUE) else NA_real_
  ok_geo <- if (has_geo_col) (is.finite(lat_v) & is.finite(lon_v) & (if (is.finite(med_lon) && med_lon > -100.0) lon_v >= -105.0 else TRUE)) else rep(TRUE, n)
  ok_v <- in_scope & needs_dna & nzchar(cat_v) & !(toupper(cat_v) %in% seq_cats) &
    (det_v %in% c("Tier_1_Gold", "Tier_2_Silver")) & ok_yr & ok_geo & !is_cent & ok_unc & !is_open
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
  urg_bonus <- ifelse(rank_v[idx_ok] %in% c("Distinct_Species_Candidate", "Formal_Subspecies_or_Variety", "Recognize_Valid_Variety", "Retain_Recognized_Variety", "Resurrect_as_Valid_Variety", "Elevate_to_Distinct_Species", "Resurrect_as_Distinct_Species"), 6.0,
                      ifelse(rank_v[idx_ok] %in% c("Retain_Recognized_Variety_Pending_Evidence", "Ecotype_Pending_Genomics", "Allopatric_Disjunct_Lineage (Morphologically_Overlapping)"), 4.5,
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

build_tier4_morph_eco_affinity_df <- function(tables_dir, focal_std, active_taxa = character(0)) {
  empty <- data.frame(taxon = character(0), morph_dist = numeric(0), eco_dist = numeric(0), n_morph = integer(0), n_eco = integer(0), stringsAsFactors = FALSE)
  ft <- if (is.null(focal_std) || length(focal_std) == 0L || is.na(focal_std[1L])) "" else trimws(as.character(focal_std[1L]))
  if (!nzchar(ft) || is.null(tables_dir) || !nzchar(tables_dir) || !dir.exists(tables_dir)) return(empty)
  m_csv <- file.path(tables_dir, "morphometric_flags.csv")
  e_csv <- file.path(tables_dir, "multimodal_conflict_flags.csv")
  if (!file.exists(m_csv) || !file.exists(e_csv)) return(empty)
  compute_cent_dist <- function(csv_p, cand_cols) {
    df <- tryCatch(utils::read.csv(csv_p, stringsAsFactors = FALSE, check.names = FALSE), error = function(e) NULL)
    if (is.null(df) || nrow(df) < 4L || !("species_standardized" %in% names(df))) return(NULL)
    sp <- trimws(as.character(df$species_standardized))
    ok_sp <- !is.na(sp) & nzchar(sp) & !(tolower(sp) %in% c("na", "unknown"))
    if (length(active_taxa) > 0L) ok_sp <- ok_sp & (tolower(sp) %in% tolower(unique(c(ft, active_taxa))))
    df <- df[ok_sp, , drop = FALSE]; sp <- sp[ok_sp]
    if (!(tolower(ft) %in% tolower(sp))) return(NULL)
    cols <- intersect(cand_cols, names(df))
    if (length(cols) < 2L) return(NULL)
    mat <- sapply(cols, function(cl) suppressWarnings(as.numeric(df[[cl]])))
    if (!is.matrix(mat)) mat <- matrix(mat, ncol = length(cols))
    keep_c <- apply(mat, 2L, function(v) sum(is.finite(v)) >= 5L && is.finite(stats::sd(v, na.rm = TRUE)) && stats::sd(v, na.rm = TRUE) > 1e-8)
    if (sum(keep_c) < 2L) return(NULL)
    mat <- scale(mat[, keep_c, drop = FALSE])
    cent_by <- lapply(split(seq_len(nrow(mat)), sp), function(idx) colMeans(mat[idx, , drop = FALSE], na.rm = TRUE))
    n_by <- vapply(split(seq_len(nrow(mat)), sp), length, integer(1))
    foc_nm <- names(cent_by)[match(tolower(ft), tolower(names(cent_by)))]
    c_foc <- cent_by[[foc_nm]]
    if (all(!is.finite(c_foc))) return(NULL)
    dists <- vapply(names(cent_by), function(nm) {
      cv <- cent_by[[nm]]; ok <- is.finite(cv) & is.finite(c_foc)
      if (sum(ok) < 2L) return(NA_real_)
      sqrt(mean((cv[ok] - c_foc[ok])^2))
    }, numeric(1))
    list(dist = dists[setdiff(names(dists), foc_nm)], n = n_by[setdiff(names(n_by), foc_nm)])
  }
  m_cols <- c("PC1", "PC2", "PC3", "PC4", "PC5", "PC6", "ECT_PC1", "ECT_PC2", "ECT_PC3", "ECT_PC4", "log_centsize_mm", "solidity", "dissection_index", "basal_cordate_index")
  e_cols <- c("bio1_temp_mean", "bio12_precip_annual", "bio4_temp_seasonality", "fine_soil_ph", "fine_soil_sand", "fine_soil_clay", "soil_ca_mg_molar_ratio", "soil_ultramafic_ni_cr_index", "lithic_outcrop_index", "wetland_seepage_index", "topo_tri_500m")
  mr <- compute_cent_dist(m_csv, m_cols); er <- compute_cent_dist(e_csv, e_cols)
  if (is.null(mr) || is.null(er)) return(empty)
  sh <- sort(intersect(names(mr$dist), names(er$dist)))
  if (length(sh) == 0L) return(empty)
  out <- data.frame(taxon = sh, morph_dist = as.numeric(mr$dist[sh]), eco_dist = as.numeric(er$dist[sh]), n_morph = as.integer(mr$n[sh]), n_eco = as.integer(er$n[sh]), stringsAsFactors = FALSE)
  out[is.finite(out$morph_dist) & is.finite(out$eco_dist), , drop = FALSE]
}

build_tier4_cyto_geo_df <- function(v_df, cyto_sum, active_taxa = character(0), max_per_taxon = 25L) {
  empty <- data.frame(species_standardized = character(0), decimalLatitude = numeric(0), decimalLongitude = numeric(0), ploidy_level = character(0), stringsAsFactors = FALSE)
  if (!is.data.frame(v_df) || nrow(v_df) == 0L || !all(c("species_standardized", "decimalLatitude", "decimalLongitude") %in% names(v_df))) return(empty)
  if (!is.data.frame(cyto_sum) || nrow(cyto_sum) == 0L || !all(c("species_standardized", "modal_ploidy_level") %in% names(cyto_sum))) return(empty)
  lat <- suppressWarnings(as.numeric(v_df$decimalLatitude)); lon <- suppressWarnings(as.numeric(v_df$decimalLongitude))
  is_c <- if ("is_centroid_or_inst_coord" %in% names(v_df)) .gap_safe_bool_r(v_df$is_centroid_or_inst_coord, nrow(v_df)) else rep(FALSE, nrow(v_df))
  sp <- trimws(as.character(v_df$species_standardized))
  ok <- is.finite(lat) & is.finite(lon) & !is_c & nzchar(sp)
  if (length(active_taxa) > 0L) ok <- ok & (tolower(sp) %in% tolower(active_taxa))
  if (!any(ok)) return(empty)
  pl_map <- stats::setNames(suppressWarnings(as.integer(cyto_sum$modal_ploidy_level)), trimws(as.character(cyto_sum$species_standardized)))
  pl_v <- unname(pl_map[sp[ok]]); has_p <- is.finite(pl_v) & pl_v >= 2L
  if (!any(has_p)) return(empty)
  df <- data.frame(species_standardized = sp[ok][has_p], decimalLatitude = lat[ok][has_p], decimalLongitude = lon[ok][has_p], ploidy_level = paste0(pl_v[has_p], "x"), stringsAsFactors = FALSE)
  do.call(rbind, lapply(split(df, df$species_standardized), function(g) {
    g <- g[order(g$decimalLatitude, g$decimalLongitude), , drop = FALSE]
    if (nrow(g) > max_per_taxon) g[unique(round(seq(1, nrow(g), length.out = max_per_taxon))), , drop = FALSE] else g
  }))
}
