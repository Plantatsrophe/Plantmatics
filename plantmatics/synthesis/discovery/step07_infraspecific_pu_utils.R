if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/synthesis/discovery/step07_infraspecific_pu_utils.R
# Positive-Unlabeled (PU) Cohort & Locus Classicus Anchor Partitioner for Stage 6B
# Historical Infraspecific & Heterotypic Resurrection Testing.
# Enforces:
#   - Genus-wide SQLite / CSV historical concept loading + transcontinental Western
#     sensu stricto reference anchor supplementation.
#   - Authority-weighted Candidate Pool (Type=1.0, Gold/Silver=0.85, Student-t-shrunk
#     Bronze=0.45; physical-only primary when n >= 8; badged Topotype <= 35 km when n < 8).
#   - Non-circular Sensu Stricto Reference Pool holding out sympatric unannotated
#     binomial sheets as PU queries (U_sym).
# Pure POSIX ERE compliant (zero Perl escapes).
# ==============================================================================

if (!exists("clean_nonempty_chr_r", mode = "function") && file.exists("plantmatics/core/r_bridge/db_r_common_utils.R")) source("plantmatics/core/r_bridge/db_r_common_utils.R")
if (!exists("compute_scale_free_spatial_eco_gate_r", mode = "function") && file.exists("plantmatics/synthesis/discovery/step07_scale_free_spatial_gate.R")) source("plantmatics/synthesis/discovery/step07_scale_free_spatial_gate.R")
.nz_infra <- function(x) clean_nonempty_chr_r(x)

.norm_reg_infra <- function(x) {
  s <- gsub("^_+|_+$", "", gsub("[^a-z0-9]+", "_", tolower(.nz_infra(x))))
  s[s %in% c("", "unassigned", "unknown", "unknown_ecoregion")] <- ""
  s
}

load_historical_concepts_and_links_r <- function(focal_taxon, db_path = NULL) {
  sp_clean <- trimws(as.character(focal_taxon))
  concepts_df <- data.frame()
  vhc_df <- data.frame()

  if (requireNamespace("DBI", quietly = TRUE) && requireNamespace("RSQLite", quietly = TRUE)) {
    eff_db <- if (!is.null(db_path) && nzchar(as.character(db_path))) as.character(db_path)
      else if (nzchar(Sys.getenv("PLANTMATICS_DB_PATH"))) Sys.getenv("PLANTMATICS_DB_PATH")
      else if (nzchar(Sys.getenv("PLANTMATICS_DB_PATH"))) Sys.getenv("PLANTMATICS_DB_PATH")
      else "data/plantmatics.sqlite"
    if (file.exists(eff_db)) {
      con <- tryCatch(DBI::dbConnect(RSQLite::SQLite(), dbname = eff_db, flags = RSQLite::SQLITE_RO, synchronous = NULL), error = function(e) NULL)
      if (!is.null(con)) {
        on.exit(tryCatch(DBI::dbDisconnect(con), error = function(e) NULL), add = TRUE)
        tbls <- tryCatch(DBI::dbListTables(con), error = function(e) character(0))
        if ("historical_infraspecific_concepts" %in% tbls) {
          concepts_df <- tryCatch(
            DBI::dbGetQuery(
              con,
              "SELECT * FROM historical_infraspecific_concepts WHERE parent_species = ? ORDER BY COALESCE(publication_year, 9999) ASC, concept_id ASC;",
              params = list(sp_clean)
            ),
            error = function(e) data.frame()
          )
        }
        if ("voucher_historical_concepts" %in% tbls) {
          vhc_df <- tryCatch(
            DBI::dbGetQuery(
              con,
              "SELECT * FROM voucher_historical_concepts WHERE parent_species = ? AND COALESCE(is_superseded_by_specialist, 0) = 0;",
              params = list(sp_clean)
            ),
            error = function(e) data.frame()
          )
        }
      }
    }
  }

  if (nrow(concepts_df) == 0L && file.exists("data/taxonomy/historical_infraspecific_concepts.csv")) {
    all_c <- tryCatch(utils::read.csv("data/taxonomy/historical_infraspecific_concepts.csv", stringsAsFactors = FALSE), error = function(e) data.frame())
    if (nrow(all_c) > 0L && "parent_species" %in% names(all_c)) {
      concepts_df <- all_c[.nz_infra(all_c$parent_species) == sp_clean, , drop = FALSE]
    }
  }
  list(concepts = concepts_df, vhc = vhc_df)
}

supplement_transcontinental_ss_anchors_r <- function(df, focal_taxon, db_path = NULL) {
  sp_clean <- trimws(as.character(focal_taxon))
  trans_taxa <- c("Packera pseudaurea", "Packera paupercula", "Packera indecora", "Packera pauciflora", "Packera plattensis")
  if (!(sp_clean %in% trans_taxa) || nrow(df) == 0L) return(df)
  if (!requireNamespace("DBI", quietly = TRUE) || !requireNamespace("RSQLite", quietly = TRUE)) return(df)

  eff_db <- if (!is.null(db_path) && nzchar(as.character(db_path))) as.character(db_path)
    else if (nzchar(Sys.getenv("PLANTMATICS_DB_PATH"))) Sys.getenv("PLANTMATICS_DB_PATH")
    else "data/plantmatics.sqlite"
  if (!file.exists(eff_db)) return(df)

  con <- tryCatch(DBI::dbConnect(RSQLite::SQLite(), dbname = eff_db, flags = RSQLite::SQLITE_RO, synchronous = NULL), error = function(e) NULL)
  if (is.null(con)) return(df)
  on.exit(tryCatch(DBI::dbDisconnect(con), error = function(e) NULL), add = TRUE)

  existing_cats <- unique(.nz_infra(df$catalogNumber))
  q_sql <- "
    SELECT v.catalogNumber, COALESCE(pi.plant_individual_id, 0) AS plant_individual_id,
           v.institutionCode, v.species_standardized, v.species_raw, v.scientificName,
           v.determiner_tier, v.type_status, v.stateProvince, v.county, v.locality,
           v.decimalLatitude, v.decimalLongitude, v.doy, v.regional_group,
           v.infraspecific_taxon, v.typified_basionym, v.exsiccatae_key,
           v.is_calibrated_mm, v.is_centroid_or_inst_coord,
           pi.root_spread_ar, pi.stolon_bridge_score, pi.plant_height_mm, pi.plant_height_cm,
           pi.petiole_length_mm, pi.blade_length_mm, pi.petiole_to_blade_ratio,
           vrp.involucre_height_mm, vrp.involucre_width_mm, vrp.AR_inv, vrp.total_capitula,
           vrp.corymb_head_count_est, vrp.corymb_span_mm, vrp.corymb_flatness_ratio,
           vrp.corymb_peduncle_spacing_mm, vrp.phyllary_tip_melanism_l, vrp.radiate_head_fraction
    FROM vouchers v
    LEFT JOIN plant_individuals pi ON pi.catalogNumber = v.catalogNumber
    LEFT JOIN voucher_reproductive_phenology vrp
      ON vrp.catalogNumber = v.catalogNumber AND vrp.plant_individual_id = COALESCE(pi.plant_individual_id, 0)
    WHERE v.species_standardized = ? AND v.qc_status = 'PASS'
      AND (v.type_status IS NOT NULL AND v.type_status != ''
           OR (v.decimalLongitude IS NOT NULL AND v.decimalLongitude < -98.0
               AND v.determiner_tier IN ('Tier_0_Type', 'Tier_1_Gold', 'Tier_1b_Author_Hypothesis', 'Tier_2_Silver')));
  "
  west_v <- tryCatch(DBI::dbGetQuery(con, q_sql, params = list(sp_clean)), error = function(e) data.frame())
  if (nrow(west_v) == 0L) return(df)
  west_v <- west_v[!(.nz_infra(west_v$catalogNumber) %in% existing_cats), , drop = FALSE]
  if (nrow(west_v) == 0L) return(df)

  # Hydrate Western reference anchors via aligned EFA/ECT projection when available, falling back to latest SQLite OTU metrics
  om_tbls <- tryCatch(DBI::dbListTables(con), error = function(e) character(0))
  cats_in <- paste(sprintf("'%s'", gsub("'", "''", unique(west_v$catalogNumber))), collapse = ",")
  has_morph_match <- FALSE
  for (tb_nm in intersect(c("otu_morphometrics", "leaf_efa_harmonics"), om_tbls)) {
    om_q <- tryCatch(
      DBI::dbGetQuery(con, sprintf("SELECT * FROM %s WHERE catalogNumber IN (%s) ORDER BY rowid DESC;", tb_nm, cats_in)),
      error = function(e) data.frame()
    )
    if (nrow(om_q) == 0L) next
    om_k <- paste(om_q$catalogNumber, ifelse(is.na(om_q$plant_individual_id), 0L, om_q$plant_individual_id), sep = "||")
    om_q <- om_q[!duplicated(om_k), , drop = FALSE]
    wk <- paste(west_v$catalogNumber, west_v$plant_individual_id, sep = "||")
    ok_m <- match(wk, paste(om_q$catalogNumber, ifelse(is.na(om_q$plant_individual_id), 0L, om_q$plant_individual_id), sep = "||"))
    if (!any(!is.na(ok_m))) next
    if (!has_morph_match) {
      keep_w <- !is.na(ok_m)
      west_v <- west_v[keep_w, , drop = FALSE]
      ok_m <- ok_m[keep_w]
      has_morph_match <- TRUE
    }
    om_sub <- om_q[ok_m, , drop = FALSE]
    for (cl in setdiff(names(om_sub), names(west_v))) west_v[[cl]] <- om_sub[[cl]]
  }
  if (!has_morph_match && "extracted_leaves" %in% om_tbls) {
    el_q <- tryCatch(DBI::dbGetQuery(con, sprintf("SELECT catalogNumber, COALESCE(plant_individual_id, 0) AS plant_individual_id, aspect_ratio, solidity, circularity, basal_cordate_index, margin_serration_index, sinus_indentation_ratio, lateral_lobe_count, dissection_index, vest_white_wool_frac, vest_wool_whiteness_idx FROM extracted_leaves WHERE catalogNumber IN (%s) AND COALESCE(lm3_gates_pass, 1) = 1;", cats_in)), error = function(e) data.frame())
    if (nrow(el_q) > 0L) {
      el_agg <- stats::aggregate(. ~ catalogNumber + plant_individual_id, data = el_q, FUN = function(x) stats::median(as.numeric(x), na.rm = TRUE), na.action = stats::na.pass)
      wk <- paste(west_v$catalogNumber, west_v$plant_individual_id, sep = "||")
      ok_el <- match(wk, paste(el_agg$catalogNumber, el_agg$plant_individual_id, sep = "||"))
      if (any(!is.na(ok_el))) {
        west_v <- west_v[!is.na(ok_el), , drop = FALSE]; el_sub <- el_agg[ok_el[!is.na(ok_el)], , drop = FALSE]
        for (cl in setdiff(names(el_sub), names(west_v))) west_v[[cl]] <- el_sub[[cl]]
        has_morph_match <- TRUE
      }
    }
  }
  if (!has_morph_match) return(df)
  if (nrow(west_v) > 30L) west_v <- west_v[order(-(west_v$determiner_tier %in% c("Tier_0_Type", "Tier_1_Gold")), west_v$catalogNumber), , drop = FALSE][seq_len(30L), , drop = FALSE]
  if ("environmental_cache" %in% om_tbls) {
    ec_q <- tryCatch(DBI::dbGetQuery(con, sprintf("SELECT * FROM environmental_cache WHERE catalogNumber IN (%s) ORDER BY rowid DESC;", cats_in)), error = function(e) data.frame())
    if (nrow(ec_q) > 0L) {
      ec_q <- ec_q[!duplicated(ec_q$catalogNumber), , drop = FALSE]
      ec_m <- match(west_v$catalogNumber, ec_q$catalogNumber)
      ec_keep <- intersect(c("bio1_temp_mean", "bio4_temp_seasonality", "bio12_precip_annual", "bio15_precip_seasonality", "elevation_m", "fine_soil_ph", "fine_soil_sand", "fine_soil_clay", "fine_bedrock_depth_cm", "fine_rock_outcrop_prob", "soil_ca_mg_molar_ratio", "soil_ultramafic_ni_cr_index", "is_nwi_wetland", "is_edaphic_eligible_coord", "is_clim_eligible_coord", "topo_tri_500m"), names(ec_q))
      for (cl in ec_keep) {
        if (!(cl %in% names(west_v))) west_v[[cl]] <- ec_q[[cl]][ec_m]
      }
      if (!("lithic_outcrop_index" %in% names(west_v)) && ("fine_rock_outcrop_prob" %in% names(west_v))) west_v$lithic_outcrop_index <- west_v$fine_rock_outcrop_prob
    }
  }
  if (!("hopkins_adjusted_doy" %in% names(west_v)) && all(c("doy", "decimalLatitude", "decimalLongitude") %in% names(west_v))) {
    dy <- suppressWarnings(as.numeric(west_v$doy)); la <- suppressWarnings(as.numeric(west_v$decimalLatitude)); lo <- suppressWarnings(as.numeric(west_v$decimalLongitude))
    el <- if ("elevation_m" %in% names(west_v)) suppressWarnings(as.numeric(west_v$elevation_m)) else rep(0.0, nrow(west_v)); el[!is.finite(el)] <- 0.0
    west_v$hopkins_adjusted_doy <- ifelse(is.finite(dy) & is.finite(la) & is.finite(lo), round(dy - 4.0 * (la - 35.0) + 0.8 * (lo - (-80.0)) - 0.0328 * el, 2), NA_real_)
  }
  if (!("is_active_anthesis" %in% names(west_v))) west_v$is_active_anthesis <- is.finite(suppressWarnings(as.numeric(west_v$doy)))

  west_v$._is_western_trans_anchor <- TRUE
  for (cl in setdiff(names(df), names(west_v))) west_v[[cl]] <- NA
  west_v <- west_v[, names(df), drop = FALSE]
  rbind(df, west_v)
}

.haversine_vec_km_infra <- function(lat1, lon1, lat2, lon2) {
  rad <- pi / 180.0
  dlat <- (lat1 - lat2) * rad
  dlon <- (lon1 - lon2) * rad
  a <- sin(dlat / 2.0)^2 + cos(lat1 * rad) * cos(lat2 * rad) * sin(dlon / 2.0)^2
  6371.0 * 2.0 * asin(pmin(1.0, sqrt(pmax(0.0, a))))
}

.shrink_bronze_anchor_weights_student_t <- function(df, idx_cand, w_raw, morph_cols, nu_df = 4.0) {
  if (length(idx_cand) < 6L || length(morph_cols) < 2L) return(w_raw)
  m_cols <- intersect(morph_cols, names(df))
  if (length(m_cols) < 2L) return(w_raw)
  X <- as.matrix(sapply(m_cols, function(cl) suppressWarnings(as.numeric(df[[cl]][idx_cand]))))
  if (is.null(dim(X))) return(w_raw)
  keep_c <- vapply(seq_len(ncol(X)), function(j) sum(is.finite(X[, j])) >= 5L && isTRUE(stats::sd(X[, j], na.rm = TRUE) > 1e-6), logical(1L))
  if (sum(keep_c) < 2L) return(w_raw)
  X <- X[, keep_c, drop = FALSE]
  hi_mask <- w_raw >= 0.80
  ref_rows <- if (sum(hi_mask) >= 4L) which(hi_mask) else seq_len(nrow(X))
  meds <- apply(X[ref_rows, , drop = FALSE], 2L, function(v) { ok <- is.finite(v); if (any(ok)) stats::median(v[ok]) else 0.0 })
  mads <- apply(X[ref_rows, , drop = FALSE], 2L, function(v) {
    ok <- is.finite(v)
    if (sum(ok) < 2L) return(1.0)
    s <- max(1.4826 * stats::mad(v[ok], constant = 1.0), stats::sd(v[ok]), 1e-4)
    if (is.finite(s) && s > 1e-4) s else 1.0
  })
  for (j in seq_len(ncol(X))) X[!is.finite(X[, j]), j] <- meds[j]
  Z <- sweep(sweep(X, 2L, meds, "-"), 2L, mads, "/")
  d2 <- rowSums(Z^2); d2[!is.finite(d2)] <- 0.0
  p_dim <- ncol(Z)
  br_mask <- w_raw < 0.70
  if (any(br_mask)) {
    w_raw[br_mask] <- round(w_raw[br_mask] * ((nu_df + p_dim) / (nu_df + pmax(0.0, d2[br_mask]))), 4)
  }
  w_raw
}

build_concept_pu_partition <- function(df, concept_row, vhc_df, focal_taxon, morph_cols = character(0)) {
  n <- nrow(df)
  cid <- as.character(concept_row$concept_id[1L])
  cat_v <- .nz_infra(df$catalogNumber)
  lat_v <- if ("decimalLatitude" %in% names(df)) suppressWarnings(as.numeric(df$decimalLatitude)) else rep(NA_real_, n)
  lon_v <- if ("decimalLongitude" %in% names(df)) suppressWarnings(as.numeric(df$decimalLongitude)) else rep(NA_real_, n)
  cent_q <- if ("is_centroid_or_inst_coord" %in% names(df)) (!is.na(df$is_centroid_or_inst_coord) & as.integer(df$is_centroid_or_inst_coord) == 1L) else rep(FALSE, n)
  geo_ok <- is.finite(lat_v) & is.finite(lon_v) & !cent_q
  reg_v <- if ("regional_group" %in% names(df)) .nz_infra(df$regional_group) else rep("", n)
  st_v <- if ("stateProvince" %in% names(df)) toupper(.nz_infra(df$stateProvince)) else rep("", n)
  cty_v <- if ("county" %in% names(df)) tolower(gsub("[[:space:]]+(county|parish|co[.]?)$", "", .nz_infra(df$county), ignore.case = TRUE)) else rep("", n)
  tier_v <- if ("determiner_tier" %in% names(df)) .nz_infra(df$determiner_tier) else rep("Tier_3_Bronze", n)
  is_basal_v <- if ("morph_tier_source" %in% names(df)) !(.nz_infra(df$morph_tier_source) %in% c("Cauline_Only_Fallback", "Transitional_Passive")) else rep(TRUE, n)

  # 1. Extract physically annotated & type vouchers from `vhc_df` (plus regex fallback on `species_raw` if `vhc_df` empty)
  cand_vhc <- if (nrow(vhc_df) > 0L) vhc_df[.nz_infra(vhc_df$concept_id) == cid & .nz_infra(vhc_df$assignment_role) == "Candidate_Concept", , drop = FALSE] else data.frame()
  aut_vhc <- if (nrow(vhc_df) > 0L) vhc_df[.nz_infra(vhc_df$assignment_role) %in% c("Autonym_Control", "Homotypic_Parent_Type"), , drop = FALSE] else data.frame()
  rival_cats <- if (nrow(vhc_df) > 0L) unique(.nz_infra(vhc_df$catalogNumber[.nz_infra(vhc_df$concept_id) != cid & .nz_infra(vhc_df$assignment_role) == "Candidate_Concept"])) else character(0)
  aut_cats <- unique(.nz_infra(aut_vhc$catalogNumber))
  hom_type_cats <- if (nrow(aut_vhc) > 0L) unique(.nz_infra(aut_vhc$catalogNumber[.nz_infra(aut_vhc$assignment_role) == "Homotypic_Parent_Type"])) else character(0)

  cand_wt_map <- if (nrow(cand_vhc) > 0L) stats::setNames(suppressWarnings(as.numeric(cand_vhc$authority_weight)), .nz_infra(cand_vhc$catalogNumber)) else numeric(0)
  cand_typ_cats <- if (nrow(cand_vhc) > 0L) unique(.nz_infra(cand_vhc$catalogNumber[suppressWarnings(as.integer(cand_vhc$is_nomenclatural_type)) == 1L])) else character(0)

  if (length(cand_wt_map) == 0L && nzchar(.nz_infra(concept_row$synonym_regex_posix[1L]))) {
    ere_pat <- as.character(concept_row$synonym_regex_posix[1L])
    if (ere_pat != "^$" && "species_raw" %in% names(df)) {
      m_rx <- tryCatch(grepl(ere_pat, .nz_infra(df$species_raw), ignore.case = TRUE, perl = FALSE), error = function(e) rep(FALSE, n))
      if (any(m_rx)) {
        fb_w <- ifelse(tier_v[m_rx] %in% c("Tier_0_Type", "Tier_1_Gold", "Tier_1b_Author_Hypothesis", "Tier_2_Silver"), 0.85, 0.45)
        cand_wt_map <- stats::setNames(fb_w, cat_v[m_rx])
      }
    }
  }

  idx_phys <- which((cat_v %in% names(cand_wt_map)) & (is_basal_v | (cat_v %in% cand_typ_cats)))
  w_phys <- unname(cand_wt_map[cat_v[idx_phys]])
  w_phys[!is.finite(w_phys)] <- 0.45
  n_phys_sheets <- length(unique(cat_v[idx_phys]))
  n_phys_otus <- length(idx_phys)

  # 2. Topotype Supplementation strictly when `n_phys_otus < 8` (Decision 5)
  idx_topo <- integer(0); idx_label_topo <- integer(0)
  lc_lat <- suppressWarnings(as.numeric(concept_row$locus_classicus_lat[1L]))
  lc_lon <- suppressWarnings(as.numeric(concept_row$locus_classicus_lon[1L]))
  lc_rad <- suppressWarnings(as.numeric(concept_row$locus_classicus_radius_km[1L]))
  if (!is.finite(lc_rad) || lc_rad <= 0.0) lc_rad <- 35.0
  lc_ctys <- tolower(trimws(unlist(strsplit(.nz_infra(concept_row$locus_classicus_counties[1L]), ";", fixed = TRUE))))
  lc_ctys <- lc_ctys[nzchar(lc_ctys)]
  lc_sub <- tolower(.nz_infra(concept_row$protologue_substrate[1L]))

  # Guard against missing or stale curated locus classicus coords when concordant physical types exist in `df`
  if (length(cand_typ_cats) > 0L) {
    t_idx <- which((cat_v %in% cand_typ_cats) & geo_ok)
    if (length(t_idx) > 0L) {
      t_lat <- stats::median(lat_v[t_idx]); t_lon <- stats::median(lon_v[t_idx])
      t_spread <- if (length(t_idx) >= 2L) max(.haversine_vec_km_infra(lat_v[t_idx], lon_v[t_idx], t_lat, t_lon)) else 0.0
      if (t_spread <= 35.0 && (!is.finite(lc_lat) || !is.finite(lc_lon) || .haversine_vec_km_infra(lc_lat, lc_lon, t_lat, t_lon) > 25.0)) {
        lc_lat <- t_lat; lc_lon <- t_lon
      }
      t_ct <- unique(cty_v[t_idx][nzchar(cty_v[t_idx])])
      if (length(t_ct) > 0L) lc_ctys <- unique(c(lc_ctys, t_ct))
    }
  }

  if (n_phys_sheets < 8L && is.finite(lc_lat) && is.finite(lc_lon)) {
    d_lc <- ifelse(geo_ok, .haversine_vec_km_infra(lat_v, lon_v, lc_lat, lc_lon), Inf)
    cty_ok <- if (length(lc_ctys) > 0L) (!nzchar(cty_v) | (cty_v %in% lc_ctys) | (d_lc <= pmin(lc_rad, 25.0))) else (d_lc <= lc_rad)
    sub_ok <- rep(TRUE, n)
    if (grepl("serpentin|ultramafic|mafic|shale|granit|carbonate|limestone|gypsum", lc_sub)) {
      lith_v <- if ("lithic_outcrop_index" %in% names(df)) suppressWarnings(as.numeric(df$lithic_outcrop_index)) else rep(NA_real_, n)
      ph_v <- if ("fine_soil_ph" %in% names(df)) suppressWarnings(as.numeric(df$fine_soil_ph)) else rep(NA_real_, n)
      if (grepl("carbonate|limestone|gypsum|dolomite", lc_sub) && any(is.finite(ph_v))) sub_ok <- !is.finite(ph_v) | (ph_v >= 5.6)
      if (grepl("flatrock|shale|barren|serpentin", lc_sub) && any(is.finite(lith_v))) sub_ok <- !is.finite(lith_v) | (lith_v >= 0.15)
    }
    elig_topo <- which(geo_ok & (d_lc <= lc_rad) & cty_ok & sub_ok & is_basal_v &
                         !(cat_v %in% c(names(cand_wt_map), rival_cats, aut_cats)))
    idx_topo <- elig_topo
  }
  # Pre-GPS label-substrate & Zahn/Reverse-Jackknife allopatric county topotype rescue
  if (n_phys_sheets < 8L && length(lc_ctys) > 0L) {
    loc_v <- tolower(if ("locality" %in% names(df)) .nz_infra(df$locality) else rep("", n))
    ht_v <- tolower(if ("habitat_text_class" %in% names(df)) .nz_infra(df$habitat_text_class) else rep("", n))
    txt_all <- paste(loc_v, ht_v)
    cty_lbl_hit <- (cty_v %in% lc_ctys) | vapply(loc_v, function(s) any(vapply(lc_ctys, function(cc) grepl(cc, s, fixed = TRUE), logical(1L))), logical(1L))

    # Build substrate-aligned habitat vocabulary covering lithic, peatland, alluvial/riparian, and savanna concepts
    sub_pats <- character(0)
    if (grepl("gypsum|serpentin|ultramafic|limestone|dolomite|calcareous|carbonate|glade|shale|barren|flatrock|granit|cliff|ledge|mafic|amphibolite|traprock", lc_sub)) {
      sub_pats <- c(sub_pats, "gypsum|serpentin|ultramafic|limestone|dolomite|calcareous|carbonate|glade|shale|barren|flatrock|granit|cliff|ledge|mafic|amphibolite|traprock|bluff|talus|outcrop")
    }
    if (grepl("fen|bog|mire|peat", lc_sub)) {
      sub_pats <- c(sub_pats, "fen|bog|mire|peat|seep|calcareous")
    }
    if (grepl("alluvi|floodplain|river|bottomland|swamp|marsh|wet_meadow|wetland|riparian|meadow", lc_sub)) {
      sub_pats <- c(sub_pats, "alluvi|floodplain|river|bottomland|swamp|marsh|seep|creek|stream|slough|hammock|meadow|wet")
    }
    if (grepl("savanna|pine|sand|siliciclastic|prairie", lc_sub)) {
      sub_pats <- c(sub_pats, "savanna|pine|flatwoods|sand|prairie|seep|barren")
    }
    sub_lbl_hit <- if (length(sub_pats) > 0L) grepl(paste(unique(sub_pats), collapse = "|"), txt_all) else rep(FALSE, n)

    # Scale-free Zahn + Reverse-Jackknife allopatric locus_classicus county check (zero hardcoded km thresholds)
    lc_is_allo <- FALSE
    has_rival_in_lc <- length(rival_cats) > 0L && any((cat_v %in% rival_cats) & (cty_v %in% lc_ctys))
    if (!has_rival_in_lc && exists("is_zahn_rjk_allopatric_group_r", mode = "function")) {
      lc_geo_grp <- unique(c(idx_phys[geo_ok[idx_phys]], idx_topo[geo_ok[idx_topo]]))
      ext_geo_all <- which(geo_ok & !(cty_v %in% lc_ctys) & !(cat_v %in% c(names(cand_wt_map), cat_v[idx_topo])))
      if (length(lc_geo_grp) >= 1L && length(ext_geo_all) >= 4L) {
        lc_is_allo <- isTRUE(is_zahn_rjk_allopatric_group_r(lat_v, lon_v, geo_ok, lc_geo_grp, ext_geo_all)$is_allopatric)
      } else if (is.finite(lc_lat) && is.finite(lc_lon) && length(ext_geo_all) >= 4L) {
        lc_is_allo <- isTRUE(is_zahn_rjk_allopatric_group_r(
          c(lat_v, lc_lat), c(lon_v, lc_lon), c(geo_ok, TRUE), n + 1L, ext_geo_all
        )$is_allopatric)
      }
    }

    idx_label_topo <- which(!geo_ok & cty_lbl_hit & (sub_lbl_hit | lc_is_allo) & is_basal_v &
                              !(seq_len(n) %in% idx_topo) & !(cat_v %in% c(names(cand_wt_map), rival_cats, aut_cats)))
  }

  idx_cand <- c(idx_phys, idx_topo, idx_label_topo)
  n_cand_sheets <- length(unique(cat_v[idx_cand]))
  w_cand <- c(w_phys, rep(0.65, length(idx_topo)), rep(0.50, length(idx_label_topo)))
  w_cand <- .shrink_bronze_anchor_weights_student_t(df, idx_cand, w_cand, morph_cols)
  anchor_mode <- if (n_phys_sheets >= 8L) "Physical_Types_and_Slips"
    else if ((length(idx_topo) + length(idx_label_topo)) > 0L && n_cand_sheets >= 8L) "Topotype_Supplemented"
    else if (n_phys_sheets > 0L) "Physical_Under_8"
    else "Unanchored"
  phys_status <- if (n_phys_sheets >= 8L) "Adequate_Physical_Anchors" else sprintf("Data_Deficient_Physical_N_%d", n_phys_sheets)

  # 3. Clean Sensu Stricto Reference Pool (P_ss) & Sympatric Unlabeled Holdout (U_sym)
  lc_parent <- if (exists(".resolve_locus_classicus_mask_s06d", mode = "function")) .resolve_locus_classicus_mask_s06d(df)$mask else rep(FALSE, n)
  is_west_tr <- if ("._is_western_trans_anchor" %in% names(df)) (!is.na(df$._is_western_trans_anchor) & as.logical(df$._is_western_trans_anchor)) else rep(FALSE, n)

  # Scale-free candidate sympatric zone (Zahn depth-2 MST + Reverse-Jackknife when N >= 5; ecoregion + substrate envelope when N < 5)
  reg_k <- .norm_reg_infra(reg_v)
  cand_regs <- reg_k[idx_cand][nzchar(reg_k[idx_cand])]
  proto_regs <- .norm_reg_infra(unlist(strsplit(.nz_infra(concept_row$protologue_ecoregions[1L]), ";", fixed = TRUE)))
  proto_regs <- proto_regs[nzchar(proto_regs)]
  sym_regs <- unique(c(proto_regs, if (length(cand_regs) > 0L) names(table(cand_regs)[table(cand_regs) >= max(2L, ceiling(0.12 * length(cand_regs)))]) else character(0)))

  sg_pu <- if (exists("compute_scale_free_spatial_eco_gate_r", mode = "function") && length(idx_cand) > 0L) {
    compute_scale_free_spatial_eco_gate_r(df, idx_cand, seq_len(n), proto_regs = sym_regs)
  } else {
    list(in_scale_free_zone = (nzchar(reg_k) & (reg_k %in% sym_regs)), adaptive_radius_km = NA_real_)
  }
  sf_zone <- as.logical(sg_pu$in_scale_free_zone)
  sf_zone[is.na(sf_zone)] <- FALSE
  in_sym_zone <- (nzchar(reg_k) & (reg_k %in% sym_regs)) | sf_zone

  pub_yr_c <- suppressWarnings(as.integer(concept_row$publication_year[1L]))
  aut_only <- aut_vhc[.nz_infra(aut_vhc$assignment_role) == "Autonym_Control", , drop = FALSE]
  post_pub_aut_cats <- if (nrow(aut_only) > 0L) {
    ay <- suppressWarnings(as.integer(aut_only$annotation_year))
    at <- .nz_infra(aut_only$authority_tier)
    ok_sym_aut <- (at %in% c("Tier_0_Type", "Tier_1_Gold", "Tier_1b_Author_Hypothesis", "Tier_2_Silver")) &
      (!is.finite(pub_yr_c) | (is.finite(ay) & ay >= pub_yr_c))
    unique(.nz_infra(aut_only$catalogNumber[ok_sym_aut]))
  } else character(0)
  valid_aut_mask <- ((cat_v %in% aut_cats) & !in_sym_zone) | (cat_v %in% post_pub_aut_cats)
  explicit_ss <- (valid_aut_mask | (cat_v %in% hom_type_cats) | lc_parent | is_west_tr) & !(cat_v %in% c(cat_v[idx_cand], rival_cats)) & is_basal_v

  unlabeled_binomial <- !(cat_v %in% c(cat_v[idx_cand], rival_cats, hom_type_cats)) & !valid_aut_mask & !lc_parent & !is_west_tr & is_basal_v
  eco_v <- if ("ecotype_regime" %in% names(df)) .nz_infra(df$ecotype_regime) else rep("", n)
  ss_eco_v <- if ("sensu_stricto_ecotype_regime" %in% names(df)) .nz_infra(df$sensu_stricto_ecotype_regime) else rep("", n)
  ss_eco_tok <- if (any(nzchar(ss_eco_v))) names(sort(table(ss_eco_v[nzchar(ss_eco_v)]), decreasing = TRUE))[1L] else ""
  in_ss_eco <- if (nzchar(ss_eco_tok) && any(eco_v == ss_eco_tok)) (!nzchar(eco_v) | (eco_v == ss_eco_tok)) else rep(TRUE, n)

  # Seed parent sensu stricto home ecoregions strictly from homotypic types or parent locus classicus
  ss_seed_idx <- which(((cat_v %in% hom_type_cats) | lc_parent) & !(cat_v %in% c(cat_v[idx_cand], rival_cats)) & nzchar(reg_k))
  ss_home_regs <- if (length(ss_seed_idx) > 0L) unique(reg_k[ss_seed_idx]) else character(0)
  cand_in_ss_home <- length(intersect(sym_regs, ss_home_regs)) > 0L

  idx_usym <- which(unlabeled_binomial & in_sym_zone & !(cand_in_ss_home & in_ss_eco & (reg_k %in% ss_home_regs)))
  allopatric_ss <- unlabeled_binomial & !in_sym_zone & in_ss_eco & geo_ok &
    (tier_v %in% c("Tier_0_Type", "Tier_1_Gold", "Tier_1b_Author_Hypothesis", "Tier_2_Silver"))
  if (cand_in_ss_home) {
    home_ss <- unlabeled_binomial & (reg_k %in% ss_home_regs) & in_ss_eco & geo_ok &
      (tier_v %in% c("Tier_0_Type", "Tier_1_Gold", "Tier_1b_Author_Hypothesis", "Tier_2_Silver"))
    allopatric_ss <- allopatric_ss | home_ss
  }
  if (sum(explicit_ss | allopatric_ss) < 12L) {
    allopatric_ss <- unlabeled_binomial & !in_sym_zone & in_ss_eco & geo_ok
  }

  idx_ss <- which(explicit_ss | allopatric_ss)
  w_ss <- ifelse(cat_v[idx_ss] %in% hom_type_cats, 1.0,
                 ifelse(cat_v[idx_ss] %in% aut_cats | lc_parent[idx_ss] | is_west_tr[idx_ss], 0.90, 0.75))

  list(
    concept_id = cid,
    idx_cand = idx_cand,
    w_cand = w_cand,
    idx_phys = idx_phys,
    idx_topo = idx_topo,
    idx_label_topo = idx_label_topo,
    idx_ss = idx_ss,
    w_ss = w_ss,
    idx_usym = idx_usym,
    cand_type_cats = cand_typ_cats,
    hom_type_cats = hom_type_cats,
    post_pub_aut_cats = post_pub_aut_cats,
    adaptive_radius_km = sg_pu$adaptive_radius_km,
    anchor_mode = anchor_mode,
    physical_only_status = phys_status,
    n_phys_sheets = n_phys_sheets,
    n_phys_otus = n_phys_otus,
    n_topo_otus = length(idx_topo),
    n_label_topo_otus = length(idx_label_topo),
    sym_ecoregions = sym_regs,
    in_sym_zone = in_sym_zone
  )
}
