#!/usr/bin/env Rscript
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/synthesis/genomic_cyto/step07_cytogeography_gigas_utils.R
# Project: Plantmatics Integrative Morphometrics and Phylogenomics Pipeline (NCU)
# Description:
#   Exploratory Polyploid Gigas and Cytogeographic Topotype Deme Screen for
#   multi-cytotype Packera species. Uses O(N log N) FNN::get.knnx() 3D chord
#   matching (<= 5.0 km) against published cytological_records localities paired
#   with ruler-calibrated Gigas stature traits (`involucre_height_mm` and
#   `basal_blade_area_mm2` / `area_mm2`) and Step 06 read-ratio `inferred_cytotype`.
#   Seeds exploratory Stream A hypotheses (`cytogeo_deme_id`) and ranks flow-
#   cytometry targets without altering strict C1/C2 formal barrier rules.
# Pure POSIX ERE compliant (zero Perl escapes).
# ==============================================================================

if (!exists("clean_nonempty_chr_r", mode = "function") && file.exists("plantmatics/core/r_bridge/db_r_common_utils.R")) {
  source("plantmatics/core/r_bridge/db_r_common_utils.R")
}

.s07_cg_nz <- function(x) {
  if (exists("clean_nonempty_chr_r", mode = "function")) return(clean_nonempty_chr_r(x))
  out <- trimws(as.character(x)); out[is.na(out) | tolower(out) %in% c("na", "nan", "none", "null")] <- ""; out
}

.latlon_to_xyz_cg <- function(lat_deg, lon_deg) {
  rlat <- lat_deg * pi / 180.0; rlon <- lon_deg * pi / 180.0
  cbind(cos(rlat) * cos(rlon), cos(rlat) * sin(rlon), sin(rlat))
}

.fetch_published_cytolocalities_r <- function(focal_taxon, db_path = NULL) {
  eff_db <- if (!is.null(db_path) && nzchar(as.character(db_path))) as.character(db_path)
    else if (nzchar(Sys.getenv("PLANTMATICS_DB_PATH"))) Sys.getenv("PLANTMATICS_DB_PATH")
    else "data/plantmatics.sqlite"
  if (!file.exists(eff_db) || !requireNamespace("DBI", quietly = TRUE) || !requireNamespace("RSQLite", quietly = TRUE)) return(data.frame())
  con <- tryCatch(DBI::dbConnect(RSQLite::SQLite(), dbname = eff_db, flags = RSQLite::SQLITE_RO, synchronous = NULL), error = function(e) NULL)
  if (is.null(con)) return(data.frame())
  on.exit(tryCatch(DBI::dbDisconnect(con), error = function(e) NULL), add = TRUE)
  tbls <- tryCatch(DBI::dbListTables(con), error = function(e) character(0))
  if (!("cytological_records" %in% tbls)) return(data.frame())
  cols <- tryCatch(DBI::dbListFields(con, "cytological_records"), error = function(e) character(0))
  lat_c <- intersect(c("decimalLatitude", "latitude"), cols)[1L]
  lon_c <- intersect(c("decimalLongitude", "longitude"), cols)[1L]
  if (is.na(lat_c) || is.na(lon_c) || !("ploidy_level" %in% cols)) return(data.frame())
  q <- sprintf("SELECT species_standardized, ploidy_level, %s AS lat, %s AS lon FROM cytological_records WHERE species_standardized = ? AND ploidy_level IS NOT NULL AND %s IS NOT NULL AND %s IS NOT NULL;", lat_c, lon_c, lat_c, lon_c)
  tryCatch(DBI::dbGetQuery(con, q, params = list(trimws(as.character(focal_taxon)))), error = function(e) data.frame())
}

run_stage06_cytogeography_gigas_screen_r <- function(
  df, focal_taxon, db_path = NULL, out_reports = NULL, max_km = 5.0, min_group_n = 5L
) {
  if (!is.data.frame(df) || nrow(df) < 8L) return(df)
  n <- nrow(df)
  df$cytogeo_matched_ploidy <- rep(NA_integer_, n)
  df$cytogeo_gigas_z <- rep(NA_real_, n)
  df$cytogeo_deme_id <- rep("", n)

  lat_v <- if ("decimalLatitude" %in% names(df)) suppressWarnings(as.numeric(df$decimalLatitude)) else rep(NA_real_, n)
  lon_v <- if ("decimalLongitude" %in% names(df)) suppressWarnings(as.numeric(df$decimalLongitude)) else rep(NA_real_, n)
  geo_ok <- which(is.finite(lat_v) & is.finite(lon_v))

  # 1. O(N log N) FNN kd-tree <= 5.0 km match to published cytogeographic localities
  cy_pub <- .fetch_published_cytolocalities_r(focal_taxon, db_path = db_path)
  if (nrow(cy_pub) > 0L && length(geo_ok) > 0L) {
    cy_pub$lat <- suppressWarnings(as.numeric(cy_pub$lat)); cy_pub$lon <- suppressWarnings(as.numeric(cy_pub$lon))
    cy_pub$ploidy_level <- suppressWarnings(as.integer(cy_pub$ploidy_level))
    cy_pub <- cy_pub[is.finite(cy_pub$lat) & is.finite(cy_pub$lon) & is.finite(cy_pub$ploidy_level), , drop = FALSE]
    if (nrow(cy_pub) > 0L && requireNamespace("FNN", quietly = TRUE)) {
      ref_xyz <- .latlon_to_xyz_cg(cy_pub$lat, cy_pub$lon)
      qry_xyz <- .latlon_to_xyz_cg(lat_v[geo_ok], lon_v[geo_ok])
      chord_lim <- 2.0 * sin(min(pi, (as.numeric(max_km) * 1000.0) / 6371008.8) * 0.5)
      nn <- tryCatch(FNN::get.knnx(ref_xyz, qry_xyz, k = 1L), error = function(e) NULL)
      if (!is.null(nn) && length(nn$nn.dist) == length(geo_ok)) {
        hit <- which(is.finite(nn$nn.dist[, 1L]) & nn$nn.dist[, 1L] <= chord_lim)
        if (length(hit) > 0L) df$cytogeo_matched_ploidy[geo_ok[hit]] <- cy_pub$ploidy_level[nn$nn.index[hit, 1L]]
      }
    }
  }

  # 2. Ruler-calibrated Gigas composite Z-score (`involucre_height_mm` + `basal_blade_area_mm2` / `area_mm2`)
  is_cal <- if ("is_calibrated_mm" %in% names(df)) (!is.na(df$is_calibrated_mm) & as.logical(df$is_calibrated_mm)) else rep(FALSE, n)
  area_col <- intersect(c("basal_blade_area_mm2", "area_mm2"), names(df))[1L]
  gigas_cols <- c(intersect("involucre_height_mm", names(df)), if (!is.na(area_col)) area_col else character(0))
  z_list <- list()
  for (gc in gigas_cols) {
    vv <- suppressWarnings(as.numeric(df[[gc]])); vv[!is_cal | vv <= 0.0] <- NA_real_
    lv <- ifelse(is.finite(vv), log10(vv), NA_real_)
    ok <- is.finite(lv)
    if (sum(ok) >= 8L) {
      med <- stats::median(lv[ok]); sdv <- max(1.4826 * stats::mad(lv[ok], constant = 1.0), stats::sd(lv[ok]), 1e-4)
      z_list[[gc]] <- (lv - med) / sdv
    }
  }
  if (length(z_list) > 0L) {
    zm <- do.call(cbind, z_list)
    df$cytogeo_gigas_z <- round(apply(zm, 1L, function(r) if (any(is.finite(r))) mean(r[is.finite(r)]) else NA_real_), 4)
  }

  # 3. Synthesize exploratory `cytogeo_deme_id` strictly for Stream A seeding & flow-cytometry prioritization
  rad_pl <- rep(NA_integer_, n)
  if ("inferred_cytotype" %in% names(df)) {
    ic_s <- tolower(.s07_cg_nz(df$inferred_cytotype))
    m_px <- regexpr("^[0-9]+x", ic_s)
    hit_px <- which(m_px > 0L)
    if (length(hit_px) > 0L) rad_pl[hit_px] <- suppressWarnings(as.integer(sub("x$", "", regmatches(ic_s, m_px))))
  }
  eff_pl <- ifelse(is.finite(df$cytogeo_matched_ploidy), df$cytogeo_matched_ploidy, rad_pl)
  lbl <- ifelse(is.finite(eff_pl), paste0("Cytogeo_", eff_pl, "x"), "")
  if (sum(table(lbl[nzchar(lbl)]) >= min_group_n) < 2L && sum(is.finite(df$cytogeo_gigas_z)) >= 2L * min_group_n) {
    hi_g <- is.finite(df$cytogeo_gigas_z) & (df$cytogeo_gigas_z >= 1.50)
    lo_g <- is.finite(df$cytogeo_gigas_z) & (df$cytogeo_gigas_z <= 0.50)
    if (sum(hi_g) >= min_group_n && sum(lo_g) >= min_group_n) {
      lbl <- ifelse(hi_g, "Cytogeo_Gigas_High", ifelse(lo_g, "Cytogeo_Gigas_Baseline", ""))
    }
  }
  tab_l <- table(lbl[nzchar(lbl)])
  if (sum(tab_l >= min_group_n) >= 2L) {
    keep_l <- names(tab_l[tab_l >= min_group_n])
    df$cytogeo_deme_id <- ifelse(lbl %in% keep_l, lbl, "")
  }

  # 4. Export exploratory flow-cytometry priority targets for monograph gap roadmap
  if (!is.null(out_reports) && nzchar(out_reports) && any(nzchar(df$cytogeo_deme_id) | (is.finite(df$cytogeo_gigas_z) & df$cytogeo_gigas_z >= 1.50))) {
    cand_i <- which(nzchar(df$cytogeo_deme_id) | (is.finite(df$cytogeo_gigas_z) & df$cytogeo_gigas_z >= 1.50))
    sc_v <- ifelse(is.finite(df$cytogeo_gigas_z[cand_i]), pmax(0.0, df$cytogeo_gigas_z[cand_i]) * 25.0, 15.0) +
      ifelse(is.finite(df$cytogeo_matched_ploidy[cand_i]), 30.0, 0.0)
    ord_c <- cand_i[order(-sc_v, .s07_cg_nz(df$catalogNumber[cand_i]))][seq_len(min(12L, length(cand_i)))]
    out_df <- data.frame(
      species_standardized = rep(as.character(focal_taxon), length(ord_c)),
      candidate_lineage = ifelse(nzchar(df$cytogeo_deme_id[ord_c]), df$cytogeo_deme_id[ord_c], "Cytogeo_Gigas_Outlier"),
      lineage_recommended_rank = rep("Flow_Cytometry_Ploidy_Verification", length(ord_c)),
      catalogNumber = .s07_cg_nz(df$catalogNumber[ord_c]),
      determiner_tier = if ("determiner_tier" %in% names(df)) .s07_cg_nz(df$determiner_tier[ord_c]) else "",
      year = if ("year" %in% names(df)) as.character(df$year[ord_c]) else "",
      institutionCode = if ("institutionCode" %in% names(df)) .s07_cg_nz(df$institutionCode[ord_c]) else "",
      stateProvince = if ("stateProvince" %in% names(df)) .s07_cg_nz(df$stateProvince[ord_c]) else "",
      ecoregion_l3 = if ("regional_group" %in% names(df)) .s07_cg_nz(df$regional_group[ord_c]) else "",
      decimalLatitude = round(lat_v[ord_c], 5),
      decimalLongitude = round(lon_v[ord_c], 5),
      blade_cie_a_delta = if ("blade_cie_a_delta" %in% names(df)) round(suppressWarnings(as.numeric(df$blade_cie_a_delta[ord_c])), 3) else NA_real_,
      existing_nextrad_n = rep(0L, length(ord_c)),
      priority_score = round(sc_v[match(ord_c, cand_i)], 2),
      sampling_rationale = sprintf("Exploratory Gigas/cytogeography target (matched_ploidy=%s; gigas_z=%s)", ifelse(is.finite(df$cytogeo_matched_ploidy[ord_c]), paste0(df$cytogeo_matched_ploidy[ord_c], "x"), "NA"), ifelse(is.finite(df$cytogeo_gigas_z[ord_c]), sprintf("%.2f", df$cytogeo_gigas_z[ord_c]), "NA")),
      stringsAsFactors = FALSE
    )
    dir.create(out_reports, recursive = TRUE, showWarnings = FALSE)
    tmp_p <- sprintf("%s.%d.tmp", file.path(out_reports, "cytogeography_gigas_priority_targets.csv"), Sys.getpid())
    utils::write.csv(out_df, tmp_p, row.names = FALSE)
    file.rename(tmp_p, file.path(out_reports, "cytogeography_gigas_priority_targets.csv"))
  }
  df
}
