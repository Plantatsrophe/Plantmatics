if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: scripts/analysis/step07_novel_entity_niche_utils.R
# Helper utilities for independent Putative Novel Taxa (`Packera sp. nov.`)
# evaluation:
#   - Explicit opt-in `novel_entity_id` resolution (zero geographic auto-merge)
#   - <= 5 km sympatric congener / novel-entity contact detection
#   - Cross-congener edaphic/climatic/substrate & anthesis-gated phenology
#   - Shrinkage Mahalanobis morphospace sister distance & sympatric intermediacy
# Pure POSIX ERE compliant.
# ==============================================================================

.ne_chr <- function(df, cols, n) {
  for (col in cols) {
    if (col %in% names(df)) {
      s <- trimws(as.character(df[[col]]))
      s[is.na(s) | toupper(s) %in% c("", "NA", "NAN", "NONE", "NULL")] <- ""
      if (any(nzchar(s))) return(s)
    }
  }
  rep("", n)
}

.ne_num <- function(df, cols, n) {
  for (col in cols) {
    if (col %in% names(df)) {
      v <- suppressWarnings(as.numeric(df[[col]]))
      if (any(is.finite(v))) return(v)
    }
  }
  rep(NA_real_, n)
}

.ne_bool <- function(df, cols, n) {
  for (col in cols) {
    if (col %in% names(df)) {
      x <- df[[col]]
      if (is.logical(x)) return(!is.na(x) & x)
      if (is.numeric(x) || is.integer(x)) return(!is.na(x) & is.finite(x) & x != 0)
      sx <- tolower(trimws(as.character(x)))
      return(!is.na(sx) & (sx %in% c("true", "1", "t", "yes")))
    }
  }
  rep(FALSE, n)
}

.ne_haversine_km <- function(lat1, lon1, lat2, lon2) {
  p1 <- lat1 * pi / 180.0; p2 <- lat2 * pi / 180.0
  dp <- (lat2 - lat1) * pi / 180.0; dl <- (lon2 - lon1) * pi / 180.0
  a <- sin(0.5 * dp)^2 + cos(p1) * cos(p2) * (sin(0.5 * dl)^2)
  2.0 * 6371.0088 * asin(pmin(1.0, sqrt(pmax(0.0, a))))
}

.ne_mode_chr <- function(x) {
  v <- trimws(as.character(x))
  v <- v[!is.na(v) & nzchar(v) & !(tolower(v) %in% c("na", "none", "null", "unknown", "unclassified", "unrecorded", "unknown_lithology", "unresolved_congener", "packera sp. nov.", "open_set_novel_lineage"))]
  if (length(v) == 0L) "" else names(sort(table(v), decreasing = TRUE))[1L]
}

.ne_parse_ploidy_set <- function(txt_vec) {
  out <- integer(0)
  for (s in as.character(txt_vec)) {
    if (is.na(s) || !nzchar(trimws(s))) next
    ms <- regmatches(s, gregexpr("[0-9]+x", tolower(s)))[[1L]]
    if (length(ms) > 0L) out <- c(out, suppressWarnings(as.integer(sub("x$", "", ms))))
    if (grepl("^[0-9]+$", trimws(s))) out <- c(out, suppressWarnings(as.integer(trimws(s))))
  }
  sort(unique(out[is.finite(out) & out %in% c(2L, 3L, 4L, 6L, 8L)]))
}

.load_user_query_csv_r <- function(user_q_csv = "data/taxonomy/user_query_vouchers.csv") {
  if (is.null(user_q_csv) || !nzchar(user_q_csv) || !file.exists(user_q_csv)) return(data.frame())
  tryCatch(utils::read.csv(user_q_csv, stringsAsFactors = FALSE), error = function(e) data.frame())
}

resolve_novel_entity_ids_r <- function(df, user_q_csv = "data/taxonomy/user_query_vouchers.csv") {
  n <- if (is.data.frame(df)) nrow(df) else 0L
  if (n == 0L) return(character(0))
  cats <- .ne_chr(df, "catalogNumber", n); cats_u <- toupper(cats)
  sp_v <- .ne_chr(df, "species_standardized", n); cs_v <- .ne_chr(df, "concept_synonymy_status", n)
  raw_v <- .ne_chr(df, "species_raw", n); cur_eid <- .ne_chr(df, "novel_entity_id", n)
  ex_v <- tolower(.ne_chr(df, "exsiccatae_key", n))
  rep_v <- toupper(.ne_chr(df, c("replicate_pair_id", "geno_replicate_pair_id"), n))
  uq <- .load_user_query_csv_r(user_q_csv)
  uq_pop <- character(0)
  if (is.data.frame(uq) && nrow(uq) > 0L && all(c("catalogNumber", "population_id") %in% names(uq))) {
    uq_pop <- stats::setNames(trimws(as.character(uq$population_id)), toupper(trimws(as.character(uq$catalogNumber))))
    uq_pop <- uq_pop[!is.na(uq_pop) & nzchar(uq_pop)]
  }
  is_nov <- (cs_v == "Putative_Novel_Query") | (tolower(sp_v) == "packera sp. nov.") |
    (cats_u %in% names(uq_pop)) | grepl("(^|[^A-Za-z])(sp\\.?[[:space:]]*nov\\.?|nov\\.?[[:space:]]*sp\\.?)([^A-Za-z]|$)", raw_v, ignore.case = TRUE)
  out <- rep("", n)
  nov_idx <- which(is_nov)
  if (length(nov_idx) == 0L) return(out)

  uncur <- nov_idx[!(cats_u[nov_idx] %in% names(uq_pop))]
  ex_ok <- uncur[nzchar(ex_v[uncur]) & grepl("\\|", ex_v[uncur])]
  shared_ex <- character(0)
  if (length(ex_ok) >= 2L) {
    ex_tab <- tapply(cats_u[ex_ok], ex_v[ex_ok], function(z) length(unique(z[nzchar(z)])))
    shared_ex <- names(ex_tab)[as.integer(ex_tab) >= 2L]
  }
  rep_ok <- uncur[nzchar(rep_v[uncur])]
  shared_rep <- character(0)
  if (length(rep_ok) >= 2L) {
    rep_tab <- tapply(cats_u[rep_ok], rep_v[rep_ok], function(z) length(unique(z[nzchar(z)])))
    shared_rep <- names(rep_tab)[as.integer(rep_tab) >= 2L]
  }

  for (i in nov_idx) {
    cu <- cats_u[i]
    if (nzchar(cu) && (cu %in% names(uq_pop))) { out[i] <- unname(uq_pop[[cu]]); next }
    ce <- sub("^SOLO_", "", cur_eid[i])
    if (nzchar(ce) && !(tolower(ce) %in% c("packera sp. nov.", "unknown", "putative_novel_query"))) { out[i] <- ce; next }
    if (nzchar(ex_v[i]) && (ex_v[i] %in% shared_ex)) {
      tok <- gsub("[^A-Za-z0-9]+", "_", ex_v[i]); tok <- sub("^_+|_+$", "", tok)
      out[i] <- paste0("EXS_", toupper(substr(tok, 1L, 40L))); next
    }
    if (nzchar(rep_v[i]) && (rep_v[i] %in% shared_rep)) {
      tok <- gsub("[^A-Za-z0-9]+", "_", rep_v[i]); tok <- sub("^_+|_+$", "", tok)
      out[i] <- toupper(substr(tok, 1L, 40L)); next
    }
    ct <- gsub("[^A-Za-z0-9_+-]+", "", cats[i])
    out[i] <- if (nzchar(ct)) ct else sprintf("ROW%d", i)
  }
  out
}

detect_sympatric_novel_context_r <- function(df, novel_idx, eid_vec, max_km = 5.0, genomic_df = NULL) {
  n <- nrow(df)
  sym_flag <- rep(FALSE, n); sym_nov <- rep("", n); sym_cong <- rep("", n)
  lat <- .ne_num(df, c("decimalLatitude", "latitude"), n)
  lon <- .ne_num(df, c("decimalLongitude", "longitude"), n)
  cent <- .ne_bool(df, "is_centroid_or_inst_coord", n)
  sp_v <- .ne_chr(df, "species_standardized", n)
  cat_u <- toupper(.ne_chr(df, "catalogNumber", n))
  ok_geo <- is.finite(lat) & is.finite(lon) & !cent
  ref_idx <- setdiff(which(ok_geo & nzchar(sp_v) & !(tolower(sp_v) %in% c("unknown", "packera sp. nov."))), novel_idx)
  ref_lat <- lat[ref_idx]; ref_lon <- lon[ref_idx]; ref_sp <- sp_v[ref_idx]
  if (!is.null(genomic_df) && is.data.frame(genomic_df) && nrow(genomic_df) > 0L) {
    ng <- nrow(genomic_df)
    glat <- .ne_num(genomic_df, c("decimalLatitude", "latitude"), ng)
    glon <- .ne_num(genomic_df, c("decimalLongitude", "longitude"), ng)
    gsp <- .ne_chr(genomic_df, "species_standardized", ng)
    gq <- .ne_bool(genomic_df, "is_putative_novel_or_hybrid_query", ng)
    g_ok <- is.finite(glat) & is.finite(glon) & !gq & nzchar(gsp) & !(tolower(gsp) %in% c("unknown", "packera sp. nov."))
    if (any(g_ok)) { ref_lat <- c(ref_lat, glat[g_ok]); ref_lon <- c(ref_lon, glon[g_ok]); ref_sp <- c(ref_sp, gsp[g_ok]) }
  }
  nov_geo <- novel_idx[ok_geo[novel_idx]]
  for (i in nov_geo) {
    near_n <- character(0); near_r <- character(0)
    if (length(nov_geo) >= 2L) {
      d_n <- .ne_haversine_km(lat[i], lon[i], lat[nov_geo], lon[nov_geo])
      hits_n <- nov_geo[is.finite(d_n) & d_n <= max_km & (eid_vec[nov_geo] != eid_vec[i]) & (cat_u[nov_geo] != cat_u[i])]
      if (length(hits_n) > 0L) near_n <- sort(unique(eid_vec[hits_n]))
    }
    if (length(ref_sp) > 0L) {
      d_r <- .ne_haversine_km(lat[i], lon[i], ref_lat, ref_lon)
      hits_r <- which(is.finite(d_r) & d_r <= max_km)
      if (length(hits_r) > 0L) near_r <- sort(unique(ref_sp[hits_r]))
    }
    if (length(near_n) > 0L || length(near_r) > 0L) {
      sym_flag[i] <- TRUE
      sym_nov[i] <- paste(near_n, collapse = ";")
      sym_cong[i] <- paste(near_r, collapse = ";")
    }
  }
  list(sympatric_context_flag = sym_flag, sympatric_novel_entities = sym_nov, sympatric_congeners = sym_cong)
}

evaluate_novel_entity_niche_contrasts <- function(df, ref_idx, ent_rows, sister_taxon = "", morph_nearest_taxon = "") {
  n <- nrow(df)
  ed_cols <- intersect(c("fine_soil_ph", "fine_soil_sand", "fine_soil_clay", "soil_silt_pct", "fine_soil_cec", "fine_cfvo_pct", "fine_bedrock_depth_cm", "lithic_outcrop_index", "wetland_seepage_index", "elevation_m", "topo_slope_deg", "topo_tri_500m", "soil_ca_mg_molar_ratio", "soil_carbonate_c_pct"), names(df))
  cl_cols <- intersect(c("bio1_temp_mean", "bio5_max_temp_warmest_month", "bio6_min_temp_coldest_month", "bio12_precip_annual", "bio15_precip_seasonality", "bio18_precip_warmest_qtr", "summer_moisture_deficit_idx"), names(df))
  lat <- .ne_num(df, c("decimalLatitude", "latitude"), n); lon <- .ne_num(df, c("decimalLongitude", "longitude"), n)
  unc <- .ne_num(df, c("coordinateUncertainty", "coordinateUncertaintyInMeters"), n)
  cent <- .ne_bool(df, "is_centroid_or_inst_coord", n)
  fine_ok <- is.finite(lat) & is.finite(lon) & !cent & (is.na(unc) | unc <= 2000.0)
  ent_fine <- ent_rows[fine_ok[ent_rows]]
  ref_fine <- ref_idx[fine_ok[ref_idx]]
  ref_sp_v <- .ne_chr(df, "species_standardized", n)

  robust_rms_z <- function(cols, rows_q, rows_t) {
    if (length(cols) < 2L || length(rows_q) == 0L || length(rows_t) < 3L) return(NA_real_)
    zs <- numeric(0)
    for (cc in cols) {
      vq <- suppressWarnings(as.numeric(df[[cc]][rows_q])); vq <- vq[is.finite(vq)]
      vt <- suppressWarnings(as.numeric(df[[cc]][rows_t])); vt <- vt[is.finite(vt)]
      if (length(vq) == 0L || length(vt) < 3L) next
      vg <- suppressWarnings(as.numeric(df[[cc]][ref_fine])); vg <- vg[is.finite(vg)]
      med_t <- stats::median(vt); sc_t <- stats::mad(vt, constant = 1.4826)
      if (!is.finite(sc_t) || sc_t < 1e-6) sc_t <- stats::IQR(vt) / 1.349
      if (!is.finite(sc_t) || sc_t < 1e-6) sc_t <- if (length(vg) >= 5L) stats::sd(vg) else 1.0
      if (!is.finite(sc_t) || sc_t < 1e-6) next
      zs <- c(zs, min(8.0, abs(stats::median(vq) - med_t) / sc_t))
    }
    if (length(zs) < 3L) NA_real_ else round(sqrt(mean(zs^2)), 3)
  }

  min_ed_z <- NA_real_; near_eco <- ""; ed_vs_sis <- NA_real_; cl_vs_sis <- NA_real_; sub_shift <- FALSE; sub_note <- ""
  if (length(ent_fine) > 0L && length(ref_fine) >= 5L) {
    u_ref <- sort(unique(ref_sp_v[ref_fine]))
    u_ref <- u_ref[nzchar(u_ref) & !(tolower(u_ref) %in% c("unknown", "packera sp. nov."))]
    z_by_sp <- vapply(u_ref, function(tx) robust_rms_z(ed_cols, ent_fine, ref_fine[ref_sp_v[ref_fine] == tx]), numeric(1L))
    ok_z <- is.finite(z_by_sp)
    if (any(ok_z)) {
      b_i <- which.min(z_by_sp[ok_z]); min_ed_z <- unname(z_by_sp[ok_z][b_i]); near_eco <- u_ref[ok_z][b_i]
    }
    target_ref <- if (nzchar(sister_taxon) && sister_taxon %in% u_ref) sister_taxon else if (nzchar(morph_nearest_taxon) && morph_nearest_taxon %in% u_ref) morph_nearest_taxon else near_eco
    if (nzchar(target_ref)) {
      tr_rows <- ref_fine[ref_sp_v[ref_fine] == target_ref]
      ed_vs_sis <- robust_rms_z(ed_cols, ent_fine, tr_rows)
      cl_vs_sis <- robust_rms_z(cl_cols, ent_fine, tr_rows)
      ent_lith <- .ne_mode_chr(.ne_chr(df, "sgmc_lithology_class", n)[ent_fine])
      sis_lith <- .ne_mode_chr(.ne_chr(df, "sgmc_lithology_class", n)[tr_rows])
      ent_hab <- .ne_mode_chr(.ne_chr(df, "habitat_text_class", n)[ent_fine])
      sis_hab <- .ne_mode_chr(.ne_chr(df, "habitat_text_class", n)[tr_rows])
      az_cls <- c("Ultramafic_Serpentine", "Mafic_Igneous_Metamorphic", "Carbonate_Calcareous", "Felsic_Granitic_Gneiss", "Siliciclastic_Sandstone_Shale")
      lith_diff <- nzchar(ent_lith) && nzchar(sis_lith) && ent_lith != sis_lith && (ent_lith %in% az_cls || sis_lith %in% az_cls)
      out_e <- mean(.ne_bool(df, "is_rock_outcrop", n)[ent_fine]); out_s <- mean(.ne_bool(df, "is_rock_outcrop", n)[tr_rows])
      wet_e <- mean(.ne_bool(df, "is_nwi_wetland", n)[ent_fine]); wet_s <- mean(.ne_bool(df, "is_nwi_wetland", n)[tr_rows])
      hab_diff <- nzchar(ent_hab) && nzchar(sis_hab) && !(ent_hab %in% c("None", "Unknown", "Unclassified", "Unrecorded", "Matrix_Mesic")) && !(sis_hab %in% c("None", "Unknown", "Unclassified", "Unrecorded")) && ent_hab != sis_hab
      sub_shift <- isTRUE(lith_diff || abs(out_e - out_s) >= 0.45 || abs(wet_e - wet_s) >= 0.45 || hab_diff)
      sub_note <- sprintf("lith=%s vs %s; hab=%s vs %s", ifelse(nzchar(ent_lith), ent_lith, "NA"), ifelse(nzchar(sis_lith), sis_lith, "NA"), ifelse(nzchar(ent_hab), ent_hab, "NA"), ifelse(nzchar(sis_hab), sis_hab, "NA"))
    }
  }

  anth <- .ne_bool(df, "is_active_anthesis", n)
  doy_h <- .ne_num(df, c("hopkins_adjusted_doy", "doy"), n)
  ent_anth <- ent_rows[anth[ent_rows] & is.finite(doy_h[ent_rows]) & doy_h[ent_rows] >= 1.0 & doy_h[ent_rows] <= 366.0]
  delta_doy <- NA_real_
  pheno_ref <- if (nzchar(sister_taxon)) sister_taxon else if (nzchar(morph_nearest_taxon)) morph_nearest_taxon else near_eco
  if (length(ent_anth) > 0L && nzchar(pheno_ref)) {
    sis_a <- ref_idx[ref_sp_v[ref_idx] == pheno_ref & anth[ref_idx] & is.finite(doy_h[ref_idx]) & doy_h[ref_idx] >= 1.0 & doy_h[ref_idx] <= 366.0]
    if (length(sis_a) >= 3L) {
      th_e <- 2.0 * pi * (doy_h[ent_anth] / 365.25); th_s <- 2.0 * pi * (doy_h[sis_a] / 365.25)
      mu_e <- atan2(mean(sin(th_e)), mean(cos(th_e))); mu_s <- atan2(mean(sin(th_s)), mean(cos(th_s)))
      delta_doy <- round(atan2(sin(mu_e - mu_s), cos(mu_e - mu_s)) * (365.25 / (2.0 * pi)), 1)
    }
  }
  list(
    n_fine_geo = length(ent_fine), min_congener_edaphic_z = min_ed_z, nearest_eco_congener = near_eco,
    edaphic_z_vs_sister = ed_vs_sis, clim_z_vs_sister = cl_vs_sis, substrate_shift_flag = sub_shift,
    substrate_contrast_note = sub_note, n_anthesis = length(ent_anth), delta_doy_vs_sister = delta_doy
  )
}

.eval_morph_dist_and_intermediacy <- function(df, ref_idx, ent_rows, sister_taxon, sym_congeners) {
  m_cols <- intersect(c(paste0("PC", 1:5), paste0("ECT_PC", 1:3), "solidity", "dissection_index", "aspect_ratio", "basal_cordate_index", "margin_serration_index", "sinus_indentation_ratio", "petiole_to_blade_ratio"), names(df))
  if (length(m_cols) < 2L || length(ent_rows) == 0L || length(ref_idx) < 6L) return(list(morph_D_vs_sister = NA_real_, sympatric_morph_intermediate = FALSE, sym_parent_pair = ""))
  X_all <- as.matrix(df[, m_cols, drop = FALSE]); storage.mode(X_all) <- "double"
  obs_e <- which(colSums(is.finite(X_all[ent_rows, , drop = FALSE])) >= 1L & colSums(is.finite(X_all[ref_idx, , drop = FALSE])) >= 5L)
  if (length(obs_e) < 2L) return(list(morph_D_vs_sister = NA_real_, sympatric_morph_intermediate = FALSE, sym_parent_pair = ""))
  X_sub <- X_all[, obs_e, drop = FALSE]
  mu_g <- apply(X_sub[ref_idx, , drop = FALSE], 2L, stats::median, na.rm = TRUE)
  sd_g <- apply(X_sub[ref_idx, , drop = FALSE], 2L, stats::sd, na.rm = TRUE)
  keep_v <- which(is.finite(sd_g) & sd_g > 1e-6)
  if (length(keep_v) < 2L) return(list(morph_D_vs_sister = NA_real_, sympatric_morph_intermediate = FALSE, sym_parent_pair = ""))
  X_s <- sweep(sweep(X_sub[, keep_v, drop = FALSE], 2L, mu_g[keep_v], "-"), 2L, sd_g[keep_v], "/")
  ent_vec <- apply(X_s[ent_rows, , drop = FALSE], 2L, stats::median, na.rm = TRUE)
  ok_c <- which(is.finite(ent_vec))
  if (length(ok_c) < 2L) return(list(morph_D_vs_sister = NA_real_, sympatric_morph_intermediate = FALSE, sym_parent_pair = ""))
  X_s <- X_s[, ok_c, drop = FALSE]; ent_vec <- ent_vec[ok_c]; p <- length(ok_c)
  sp_r <- trimws(as.character(df$species_standardized[ref_idx]))
  X_ref <- X_s[ref_idx, , drop = FALSE]
  for (j in seq_len(p)) { na_j <- !is.finite(X_ref[, j]); if (any(na_j)) X_ref[na_j, j] <- stats::median(X_ref[!na_j, j]) }
  res_l <- lapply(split(seq_len(nrow(X_ref)), sp_r), function(ii) {
    if (length(ii) < 2L) return(NULL)
    sweep(X_ref[ii, , drop = FALSE], 2L, colMeans(X_ref[ii, , drop = FALSE]), "-")
  })
  R_m <- do.call(rbind, Filter(Negate(is.null), res_l))
  S_w <- if (!is.null(R_m) && nrow(R_m) >= 5L) (0.75 * stats::cov(R_m) + 0.25 * diag(pmax(diag(stats::cov(R_m)), 1e-3), p)) else diag(1.0, p)
  S_inv <- tryCatch(solve(S_w), error = function(e) diag(1.0 / pmax(diag(S_w), 1e-3), p))

  morph_D <- NA_real_
  if (nzchar(sister_taxon)) {
    si <- which(sp_r == sister_taxon)
    if (length(si) >= 3L) {
      dv <- ent_vec - colMeans(X_ref[si, , drop = FALSE])
      morph_D <- round(sqrt(max(0.0, as.numeric(t(dv) %*% S_inv %*% dv)) / sqrt(p)), 3)
    }
  }
  sym_inter <- FALSE; sym_pair <- ""
  sym_sp <- unique(trimws(unlist(strsplit(paste(sym_congeners, collapse = ";"), ";", fixed = TRUE))))
  sym_sp <- sym_sp[nzchar(sym_sp) & vapply(sym_sp, function(s) sum(sp_r == s) >= 3L, logical(1L))]
  if (length(sym_sp) >= 2L) {
    for (a in seq_len(length(sym_sp) - 1L)) for (b in seq(a + 1L, length(sym_sp))) {
      m1 <- colMeans(X_ref[sp_r == sym_sp[a], , drop = FALSE]); m2 <- colMeans(X_ref[sp_r == sym_sp[b], , drop = FALSE])
      ab <- m2 - m1; den <- as.numeric(t(ab) %*% S_inv %*% ab)
      if (den <= 1.0) next
      t_proj <- as.numeric(t(ent_vec - m1) %*% S_inv %*% ab) / den
      if (is.finite(t_proj) && t_proj >= 0.20 && t_proj <= 0.80) {
        orth <- (ent_vec - m1) - t_proj * ab
        d_orth <- sqrt(max(0.0, as.numeric(t(orth) %*% S_inv %*% orth)) / p)
        if (is.finite(d_orth) && d_orth <= 1.35) { sym_inter <- TRUE; sym_pair <- paste(sym_sp[a], sym_sp[b], sep = " x "); break }
      }
    }
  }
  list(morph_D_vs_sister = morph_D, sympatric_morph_intermediate = sym_inter, sym_parent_pair = sym_pair)
}

.resolve_novel_morph_nearest_r <- function(df, ref_idx, ent_rows) {
  n <- nrow(df); if (length(ent_rows) == 0L) return("")
  mts <- tolower(.ne_chr(df, "morph_tier_source", n)[ent_rows])
  rw <- ifelse(mts == "basal_rosette", 2.0, ifelse(mts == "cauline_only_fallback", 0.4, 1.0))
  bad_m <- c("", "na", "none", "null", "unknown", "unclassified", "unrecorded", "unresolved_congener", "packera sp. nov.", "open_set_novel_lineage")
  sc <- numeric(0)
  add_votes <- function(tx_col, pr_col, mult) {
    if (!(tx_col %in% names(df))) return()
    tv <- .ne_chr(df, tx_col, n)[ent_rows]
    pv <- if (nzchar(pr_col) && (pr_col %in% names(df))) .ne_num(df, pr_col, n)[ent_rows] else rep(0.65, length(ent_rows))
    pv[!is.finite(pv) | pv <= 0.0] <- 0.65
    for (k in seq_along(ent_rows)) {
      tk <- tv[k]; if (!nzchar(tk) || (tolower(tk) %in% bad_m) || pv[k] < 0.45) next
      sc[tk] <<- (if (tk %in% names(sc)) sc[[tk]] else 0.0) + rw[k] * mult * pv[k]
    }
  }
  add_votes("hgb_predicted_taxon", "hgb_posterior_prob", 1.25)
  add_votes("cda_predicted_taxon", "cda_posterior_prob", 1.15)
  add_votes("linear_cda_predicted_taxon", "linear_cda_posterior_prob", 1.00)
  sp_r <- .ne_chr(df, "species_standardized", n)[ref_idx]; tab_r <- table(sp_r[nzchar(sp_r) & !(tolower(sp_r) %in% bad_m)])
  u_mr <- names(tab_r)[as.integer(tab_r) >= 3L]
  lat <- .ne_num(df, c("decimalLatitude", "latitude"), n); lon <- .ne_num(df, c("decimalLongitude", "longitude"), n); cent <- .ne_bool(df, "is_centroid_or_inst_coord", n)
  el_ok <- ent_rows[is.finite(lat[ent_rows]) & is.finite(lon[ent_rows])]; rl_ok <- ref_idx[is.finite(lat[ref_idx]) & is.finite(lon[ref_idx]) & !cent[ref_idx]]
  for (tx in u_mr) {
    md <- .eval_morph_dist_and_intermediacy(df, ref_idx, ent_rows, tx, character(0))$morph_D_vs_sister
    if (!is.finite(md)) next
    gf <- 1.0; tr_g <- rl_ok[.ne_chr(df, "species_standardized", n)[rl_ok] == tx]
    if (length(el_ok) > 0L && length(tr_g) > 0L && is.finite(dk <- min(.ne_haversine_km(stats::median(lat[el_ok]), stats::median(lon[el_ok]), lat[tr_g], lon[tr_g]), na.rm = TRUE))) {
      gf <- if (dk <= 100.0) 1.15 else if (dk <= 350.0) 1.00 else 0.65
    }
    sc[tx] <- (if (tx %in% names(sc)) sc[[tx]] else 0.0) + sum(rw) * 1.15 * exp(-0.5 * min(16.0, md^2)) * gf
  }
  if (length(sc) == 0L && ("min_congener_taxon" %in% names(df))) {
    mt <- .ne_chr(df, "min_congener_taxon", n)[ent_rows]; mt <- mt[nzchar(mt) & !(tolower(mt) %in% bad_m)]
    if (length(mt) > 0L) return(.ne_mode_chr(mt))
  }
  if (length(sc) == 0L) "" else names(sort(sc, decreasing = TRUE))[1L]
}
