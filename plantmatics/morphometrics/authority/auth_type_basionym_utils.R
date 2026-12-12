if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/morphometrics/authority/auth_type_basionym_utils.R
# Basionym canonicalization, homotypic checks, and type/basionym centroid builder
# ==============================================================================

.canonicalize_type_basionym_vec <- function(df, fallback_taxa = NULL) {
  n <- if (is.null(df)) 0L else nrow(df)
  if (n == 0L) return(character(0))
  fb <- if (!is.null(fallback_taxa) && length(fallback_taxa) == n) {
    as.character(fallback_taxa)
  } else if ("species_standardized" %in% names(df)) {
    as.character(df$species_standardized)
  } else {
    rep("Unknown", n)
  }
  raw_v <- rep(NA_character_, n)
  if ("typified_basionym" %in% names(df)) {
    tb <- trimws(as.character(df$typified_basionym))
    hit_tb <- !is.na(tb) & nzchar(tb) & !(tolower(tb) %in% c("na", "nan", "null", "none", "unknown"))
    raw_v[hit_tb] <- tb[hit_tb]
  }
  for (tf in intersect(c("type_status", "typeStatus"), names(df))) {
    ts_s <- trimws(as.character(df[[tf]]))
    has_of <- is.na(raw_v) & !is.na(ts_s) & grepl("type[[:space:]]+of[[:space:]]+[A-Z][a-z]+[[:space:]]+[a-z][a-z-]+", ts_s, ignore.case = TRUE)
    if (any(has_of)) {
      raw_v[has_of] <- sub(".*type[[:space:]]+of[[:space:]]+", "", ts_s[has_of], ignore.case = TRUE)
    }
  }
  for (sc in intersect(c("species_raw", "verbatim_taxon_concept", "scientificName", "taxon", "species_standardized"), names(df))) {
    cand <- trimws(as.character(df[[sc]]))
    hit <- is.na(raw_v) & !is.na(cand) & nzchar(cand) & !(tolower(cand) %in% c("na", "nan", "null", "none", "unknown"))
    raw_v[hit] <- cand[hit]
  }
  raw_v[is.na(raw_v) | !nzchar(raw_v)] <- fb[is.na(raw_v) | !nzchar(raw_v)]
  parse_one <- function(s, fb_one) {
    if (is.na(s) || !nzchar(s)) return(fb_one)
    s_clean <- gsub("[[:space:]]+", " ", trimws(s))
    m_bin <- regmatches(s_clean, regexpr("^[A-Z][a-z]+[[:space:]]+[a-z][a-z-]+", s_clean))
    m_infra <- regmatches(s_clean, regexpr("^[A-Z][a-z]+[[:space:]]+[a-z][a-z-]+[[:space:]]+(var\\.|subsp\\.|ssp\\.)[[:space:]]+[a-z][a-z-]+", s_clean))
    if (length(m_infra) > 0L && nzchar(m_infra[1L]) && length(m_bin) > 0L) {
      # Strip botanical autonyms where infraspecific epithet duplicates specific epithet.
      toks_i <- strsplit(m_infra[1L], "[[:space:]]+")[[1L]]
      if (length(toks_i) >= 4L && tolower(toks_i[4L]) != tolower(toks_i[2L])) return(m_infra[1L])
    }
    m_hyb <- regmatches(s_clean, regexpr("^[A-Z][a-z]+[[:space:]]+[x×][[:space:]]*[a-z][a-z-]+", s_clean))
    if (length(m_hyb) > 0L && nzchar(m_hyb[1L])) return(gsub("[[:space:]]+", " ", m_hyb[1L]))
    if (length(m_bin) > 0L && nzchar(m_bin[1L])) return(m_bin[1L])
    fb_one
  }
  rf_key <- paste(raw_v, fb, sep = "\r")
  u_pos <- which(!duplicated(rf_key))
  u_res <- vapply(u_pos, function(i) parse_one(raw_v[i], fb[i]), character(1L))
  u_res[match(rf_key, rf_key[u_pos])]
}

.extract_terminal_epithet_stem <- function(taxon_vec) {
  chr_v <- as.character(taxon_vec)
  if (length(chr_v) == 0L) return(character(0))
  u_v <- unique(chr_v)
  u_st <- vapply(u_v, function(s) {
    if (is.na(s) || !nzchar(trimws(s))) return("")
    toks <- strsplit(tolower(trimws(s)), "[[:space:]]+")[[1L]]
    toks <- toks[!grepl("^(var\\.?|subsp\\.?|ssp\\.?|f\\.?|x|×)$", toks)]
    if (length(toks) < 2L) return(toks[length(toks)])
    ep <- gsub("[^a-z]", "", toks[length(toks)])
    sub("(us|a|um|is|e)$", "", ep)
  }, character(1L), USE.NAMES = FALSE)
  u_st[match(chr_v, u_v)]
}

# Check homotypic basionym identity honoring concept_synonymy_status, backbone_basionym_name, and replacement pairs.
.is_homotypic_sensu_stricto_basionym <- function(basionym_vec, accepted_vec, df = NULL) {
  n_b <- length(basionym_vec)
  if (n_b == 0L) return(logical(0))
  b_low <- gsub("[[:space:]]+", " ", tolower(trimws(as.character(basionym_vec))))
  a_low <- gsub("[[:space:]]+", " ", tolower(trimws(as.character(accepted_vec))))
  b_stem <- .extract_terminal_epithet_stem(basionym_vec)
  a_stem <- .extract_terminal_epithet_stem(accepted_vec)
  out <- nzchar(b_stem) & nzchar(a_stem) & (b_stem == a_stem)
  known_dubia <- (a_low == "packera dubia") & (b_low %in% c("cineraria dubia", "senecio dubius", "senecio tomentosus", "packera tomentosa"))
  out <- out | known_dubia
  if (!is.null(df) && nrow(df) == n_b) {
    if ("backbone_basionym_name" %in% names(df)) {
      bb <- gsub("[[:space:]]+", " ", tolower(trimws(as.character(df$backbone_basionym_name))))
      ok_bb <- !is.na(bb) & nzchar(bb) & nzchar(b_low) & ((bb == b_low) | startsWith(bb, paste0(b_low, " ")))
      out[ok_bb] <- TRUE
    }
    if ("concept_synonymy_status" %in% names(df)) {
      cs <- trimws(as.character(df$concept_synonymy_status))
      out[!is.na(cs) & (cs == "Heterotypic_Synonym")] <- FALSE
      out[!is.na(cs) & (cs %in% c("Homotypic_Synonym", "Accepted_Sensu_Stricto"))] <- TRUE
    }
  }
  out
}

# Identify accepted Packera infraspecific types so they remain active Tier_0_Type_Anchor controls
# while keeping species-level sensu stricto centroids anchored to homotypic autonym types.
.is_accepted_packera_infraspecific_type <- function(basionym_vec, accepted_vec, df = NULL) {
  n_b <- length(basionym_vec)
  if (n_b == 0L) return(logical(0))
  b_low <- gsub("[[:space:]]+", " ", tolower(trimws(as.character(basionym_vec))))
  a_low <- gsub("[[:space:]]+", " ", tolower(trimws(as.character(accepted_vec))))
  if (!is.null(df) && nrow(df) == n_b && "species_standardized" %in% names(df)) {
    sp_df <- gsub("[[:space:]]+", " ", tolower(trimws(as.character(df$species_standardized))))
    use_sp <- !is.na(sp_df) & grepl("^packera [a-z][a-z-]+$", sp_df)
    a_low[use_sp] <- sp_df[use_sp]
    if ("typified_basionym" %in% names(df)) {
      tb_df <- gsub("[[:space:]]+", " ", tolower(trimws(as.character(df$typified_basionym))))
      use_tb <- (!nzchar(b_low) | b_low == a_low) & !is.na(tb_df) & nzchar(tb_df)
      b_low[use_tb] <- tb_df[use_tb]
    }
  }
  cs_ok <- if (!is.null(df) && nrow(df) == n_b && "concept_synonymy_status" %in% names(df)) {
    cs <- trimws(as.character(df$concept_synonymy_status))
    is.na(cs) | !nzchar(cs) | (cs == "Infraspecific_Taxon")
  } else rep(TRUE, n_b)
  sp_ok <- grepl("^packera [a-z][a-z-]+$", a_low)
  trinom_ok <- grepl("^packera [a-z][a-z-]+ (var|subsp|ssp)[.]? [a-z][a-z-]+([[:space:]].*)?$", b_low)
  same_sp <- sp_ok & trinom_ok & vapply(seq_len(n_b), function(i) startsWith(b_low[i], paste0(a_low[i], " ")), logical(1L))
  ep_sp <- sub("^packera ([a-z][a-z-]+).*$", "\\1", a_low)
  ep_tr <- sub("^packera [a-z][a-z-]+ (var|subsp|ssp)[.]? ([a-z][a-z-]+).*$", "\\2", b_low)
  as.logical(cs_ok & same_sp & (ep_tr != ep_sp))
}

.filter_homotypic_type_rows <- function(df, type_rows, accepted_taxon) {
  if (length(type_rows) == 0L || is.null(df) || nrow(df) == 0L) return(integer(0))
  df_sub <- df[type_rows, , drop = FALSE]
  bas_sub <- .canonicalize_type_basionym_vec(df_sub, rep(accepted_taxon, length(type_rows)))
  is_homo <- .is_homotypic_sensu_stricto_basionym(bas_sub, rep(accepted_taxon, length(type_rows)), df = df_sub)
  if (any(is_homo)) type_rows[is_homo] else integer(0)
}

.US_LC_STATE_MAP <- c(
  "alabama" = "al", "arkansas" = "ar", "connecticut" = "ct", "delaware" = "de", "florida" = "fl", "georgia" = "ga",
  "illinois" = "il", "indiana" = "in", "iowa" = "ia", "kentucky" = "ky", "louisiana" = "la", "maine" = "me",
  "maryland" = "md", "massachusetts" = "ma", "michigan" = "mi", "minnesota" = "mn", "mississippi" = "ms", "missouri" = "mo",
  "nebraska" = "ne", "new hampshire" = "nh", "new jersey" = "nj", "new york" = "ny", "north carolina" = "nc", "ohio" = "oh",
  "pennsylvania" = "pa", "rhode island" = "ri", "south carolina" = "sc", "tennessee" = "tn", "texas" = "tx", "vermont" = "vt",
  "virginia" = "va", "west virginia" = "wv", "wisconsin" = "wi", "ontario" = "on", "quebec" = "qc", "new brunswick" = "nb",
  "nova scotia" = "ns", "prince edward island" = "pe", "newfoundland and labrador" = "nl", "newfoundland & labrador" = "nl",
  "newfoundland" = "nl", "labrador" = "nl", "manitoba" = "mb", "saskatchewan" = "sk", "alberta" = "ab", "british columbia" = "bc"
)

.lc_build_posix_pat <- function(tokens) {
  toks <- unique(tolower(trimws(as.character(tokens)))); toks <- toks[!is.na(toks) & nzchar(toks)]
  if (length(toks) == 0L) return("")
  parts <- vapply(toks, function(tk) if (identical(tk, "granite")) "granit[a-z]*" else if (tk %in% c("flatrock", "flat-rock")) "flat[[:space:]-]*rock[a-z]*" else if (tk %in% c("forty acre rock", "40 acre rock")) "(forty|40)[[:space:]-]+acres?[[:space:]-]+rock" else gsub("[[:space:]-]+", "[[:space:]-]+", gsub("([][+*?(){}|^$.])", "\\\\\\1", tk)), character(1L), USE.NAMES = FALSE)
  paste0("(^|[^[:alnum:]])(", paste(unique(parts[nzchar(parts)]), collapse = "|"), ")($|[^[:alnum:]])")
}

.resolve_locus_classicus_topotype_rows <- function(df, cand_rows, tx_k, strict_only = FALSE) {
  if (is.null(df) || length(cand_rows) == 0L || is.na(tx_k) || !nzchar(tx_k)) return(integer(0))
  sp_lookup <- as.character(tx_k)
  if (grepl("^(Ecotype|Morphotype|Cluster|Geno_Cluster|Subcluster|Complex)_[0-9]+", sp_lookup, ignore.case = TRUE) && "species_standardized" %in% names(df)) {
    sv <- stats::na.omit(trimws(as.character(df$species_standardized[cand_rows]))); sv <- sv[nzchar(sv) & sv != "Unknown"]
    if (length(sv) > 0L) sp_lookup <- names(sort(table(sv), decreasing = TRUE))[1L]
  }
  split_sc <- function(v) { s <- trimws(as.character(v)); if (length(s) == 0L || is.na(s[1L]) || !nzchar(s[1L])) character(0) else { xs <- trimws(unlist(strsplit(s[1L], ";", fixed = TRUE))); xs[nzchar(xs)] } }
  norm_st <- function(v) { s <- tolower(trimws(as.character(v))); s[is.na(s)] <- ""; ifelse(nchar(s) == 2L, s, ifelse(s %in% names(.US_LC_STATE_MAP), .US_LC_STATE_MAP[s], s)) }
  norm_ct <- function(v) { s <- tolower(trimws(as.character(v))); s[is.na(s)] <- ""; sub("[[:space:]]+(county|counties|parish|parishes|co\\.?)$", "", s) }
  to_b <- function(v) if (is.logical(v)) !is.na(v) & v else tolower(trimws(as.character(v))) %in% c("1", "true", "t", "yes")

  lc_txt <- ""; lc_st <- ""; lc_cnties <- character(0); lc_lat <- NA_real_; lc_lon <- NA_real_
  core_r <- 10.0; belt_r <- 28.0; loc_kws <- character(0); sub_kws <- character(0); excl_raw <- character(0)
  lc_csv <- unique(c("data/taxonomy/curated_locus_classicus.csv", file.path(Sys.getenv("PLANTMATICS_ROOT", "."), "data/taxonomy/curated_locus_classicus.csv")))
  lc_csv <- lc_csv[file.exists(lc_csv)][1L]
  if (!is.na(lc_csv) && nzchar(lc_csv)) {
    lc_tbl <- tryCatch(utils::read.csv(lc_csv, stringsAsFactors = FALSE), error = function(e) data.frame())
    hi <- if (nrow(lc_tbl) > 0L && "species_standardized" %in% names(lc_tbl)) which(tolower(trimws(as.character(lc_tbl$species_standardized))) == tolower(trimws(sp_lookup))) else integer(0)
    if (length(hi) >= 1L) {
      r <- lc_tbl[hi[1L], , drop = FALSE]; gc <- function(cl) if (cl %in% names(r) && !is.na(r[[cl]][1L])) trimws(as.character(r[[cl]][1L])) else ""
      lc_txt <- gc("locus_classicus_text"); lc_st <- norm_st(gc("locus_classicus_state")); lc_cnties <- unique(norm_ct(split_sc(gc("locus_classicus_counties"))))
      lc_lat <- suppressWarnings(as.numeric(gc("locus_classicus_lat"))); lc_lon <- suppressWarnings(as.numeric(gc("locus_classicus_lon")))
      v1 <- suppressWarnings(as.numeric(gc("core_radius_km"))); if (is.finite(v1) && v1 > 0) core_r <- v1
      v2 <- suppressWarnings(as.numeric(gc("locus_classicus_radius_km"))); if (is.finite(v2) && v2 > 0) belt_r <- v2
      loc_kws <- split_sc(gc("locality_keywords")); sub_kws <- split_sc(gc("substrate_keywords")); excl_raw <- split_sc(gc("exclude_false_localities"))
    }
  }
  if (!nzchar(lc_txt) && "locus_classicus_text" %in% names(df)) {
    v_lc <- trimws(as.character(df$locus_classicus_text[cand_rows])); v_lc <- v_lc[!is.na(v_lc) & nzchar(v_lc) & !(tolower(v_lc) %in% c("na", "null", "none"))]
    if (length(v_lc) > 0L) lc_txt <- v_lc[1L]
  }
  if (!nzchar(lc_txt) && exists("connect_packera_db", mode = "function") && !(Sys.getenv("PLANTMATICS_DEMO_MODE") == "1" || Sys.getenv("PLANTMATICS_DEMO_MODE") == "1")) {
    conn_lc <- tryCatch(connect_packera_db(read_only = TRUE), error = function(e) NULL)
    if (!is.null(conn_lc)) {
      on.exit(if (exists("disconnect_packera_db", mode = "function")) disconnect_packera_db(conn_lc) else tryCatch(DBI::dbDisconnect(conn_lc), error = function(e) NULL), add = TRUE)
      if (isTRUE(tryCatch(DBI::dbExistsTable(conn_lc, "taxon_backbone_profiles"), error = function(e) FALSE))) {
        q_lc <- tryCatch(DBI::dbGetQuery(conn_lc, "SELECT locus_classicus_text FROM taxon_backbone_profiles WHERE species_standardized = $1 LIMIT 1;", params = list(sp_lookup)), error = function(e) NULL)
        if (!is.null(q_lc) && nrow(q_lc) > 0L && !is.na(q_lc$locus_classicus_text[1L])) lc_txt <- trimws(as.character(q_lc$locus_classicus_text[1L]))
      }
    }
  }
  if (!nzchar(lc_txt) && identical(sp_lookup, "Packera dubia")) lc_txt <- "Flat Rock (SC Hwy 58 / Flat Rock Road) and Hanging Rock to Forty Acre Rock granite belt, Kershaw County and Lancaster County, South Carolina"
  if (!nzchar(lc_txt) && !(is.finite(lc_lat) && is.finite(lc_lon))) return(integer(0))

  lc_low <- tolower(gsub("[[:space:]]+", " ", lc_txt))
  if (!nzchar(lc_st)) for (snm in names(.US_LC_STATE_MAP)) if (grepl(paste0("(^|[^[:alpha:]])", snm, "($|[^[:alpha:]])"), lc_low)) { lc_st <- .US_LC_STATE_MAP[[snm]]; break }
  if (length(lc_cnties) == 0L && nzchar(lc_low)) {
    mh <- regmatches(lc_low, gregexpr("[a-z][a-z.-]*([[:space:]]+(and[[:space:]]+)?[a-z][a-z.-]*)*[[:space:]]+(county|counties|parish|parishes)", lc_low))[[1L]]
    if (length(mh) > 0L) {
      cs <- sub("[[:space:]]+(county|counties|parish|parishes)$", "", unlist(lapply(mh, function(h) trimws(unlist(strsplit(sub("[[:space:]]+(county|counties|parish|parishes)$", "", h), "[[:space:]]+and[[:space:]]+|,"))))))
      lc_cnties <- unique(gsub("^((in|near|at|from|of|around|between|the)[[:space:]]+)+", "", cs)); lc_cnties <- lc_cnties[nzchar(lc_cnties)]
    }
  }
  m <- length(cand_rows)
  st_norm <- if ("stateProvince" %in% names(df)) norm_st(df$stateProvince[cand_rows]) else rep("", m)
  cnt_norm <- if ("county" %in% names(df)) norm_ct(df$county[cand_rows]) else rep("", m)
  quar_c <- if ("is_centroid_or_inst_coord" %in% names(df)) to_b(df$is_centroid_or_inst_coord[cand_rows]) else rep(FALSE, m)
  c_loc <- if ("locality" %in% names(df)) { v <- as.character(df$locality[cand_rows]); v[is.na(v)] <- ""; v } else rep("", m)
  c_hab <- if ("habitat" %in% names(df)) { v <- as.character(df$habitat[cand_rows]); v[is.na(v)] <- ""; v } else rep("", m)
  loc_raw <- tolower(trimws(paste(c_loc, c_hab)))
  is_false_loc <- rep(FALSE, m)
  for (ex_it in excl_raw) {
    pts <- strsplit(ex_it, ":", fixed = TRUE)[[1L]]
    if (length(pts) == 2L && nzchar(es <- norm_st(pts[1L])) && nzchar(ec <- norm_ct(pts[2L])))
      is_false_loc <- is_false_loc | ((st_norm == es) & ((cnt_norm == ec) | grepl(paste0("(^|[^[:alpha:]])", ec, "($|[^[:alpha:]])"), loc_raw)))
  }
  lat_c <- intersect(c("decimalLatitude", "latitude", "lat"), names(df))[1L]; lon_c <- intersect(c("decimalLongitude", "longitude", "lon"), names(df))[1L]
  unc_c <- intersect(c("coordinateUncertainty", "coordinateUncertaintyInMeters"), names(df))[1L]
  lat_v <- if (!is.na(lat_c)) suppressWarnings(as.numeric(df[[lat_c]][cand_rows])) else rep(NA_real_, m)
  lon_v <- if (!is.na(lon_c)) suppressWarnings(as.numeric(df[[lon_c]][cand_rows])) else rep(NA_real_, m)
  unc_v <- if (!is.na(unc_c)) suppressWarnings(as.numeric(df[[unc_c]][cand_rows])) else rep(NA_real_, m)
  unc_ok <- !is.finite(unc_v) | (unc_v <= 10000.0); has_geo <- is.finite(lat_v) & is.finite(lon_v) & unc_ok
  dist_km <- rep(Inf, m)
  if (is.finite(lc_lat) && is.finite(lc_lon) && any(has_geo)) {
    rad <- pi / 180.0; a <- sin((lat_v[has_geo] - lc_lat) * rad / 2.0)^2 + cos(lc_lat * rad) * cos(lat_v[has_geo] * rad) * sin((lon_v[has_geo] - lc_lon) * rad / 2.0)^2
    dist_km[has_geo] <- 6371.0 * 2.0 * atan2(sqrt(pmax(0.0, a)), sqrt(pmax(0.0, 1.0 - a)))
  }
  loc_pat <- .lc_build_posix_pat(loc_kws); sub_pat <- .lc_build_posix_pat(sub_kws)
  loc_hit <- if (nzchar(loc_pat)) grepl(loc_pat, loc_raw) else rep(FALSE, m)
  sub_hit <- if (nzchar(sub_pat)) grepl(sub_pat, loc_raw) else rep(FALSE, m)
  outcrop_hit <- (if ("is_rock_outcrop" %in% names(df)) to_b(df$is_rock_outcrop[cand_rows]) else rep(FALSE, m)) |
    (if ("lithic_outcrop_index" %in% names(df)) { li <- suppressWarnings(as.numeric(df$lithic_outcrop_index[cand_rows])); is.finite(li) & li >= 0.35 } else rep(FALSE, m))

  base_ok <- !quar_c & !is_false_loc & unc_ok
  st_geo_ok <- base_ok & (!nzchar(lc_st) | !nzchar(st_norm) | (st_norm == lc_st))
  st_strict <- base_ok & (if (nzchar(lc_st)) st_norm == lc_st else rep(FALSE, m))
  cnt_ok <- if (length(lc_cnties) > 0L) (cnt_norm %in% lc_cnties) | (!nzchar(cnt_norm) & grepl(paste0("(^|[^[:alpha:]])(", paste(lc_cnties, collapse = "|"), ")($|[^[:alpha:]])"), loc_raw)) else rep(nzchar(lc_st), m)

  t1_m <- (st_geo_ok & has_geo & (dist_km <= core_r)) | (st_geo_ok & has_geo & (dist_km <= belt_r) & (loc_hit | sub_hit | outcrop_hit)) | (st_strict & !has_geo & cnt_ok & loc_hit & sub_hit)
  if (isTRUE(strict_only)) return(cand_rows[t1_m | (st_strict & cnt_ok & (loc_hit | (!has_geo & sub_hit)))])
  if (sum(t1_m) >= 2L) return(cand_rows[t1_m])
  t2_m <- t1_m | (st_geo_ok & has_geo & (dist_km <= belt_r)) | (st_strict & cnt_ok & (loc_hit | sub_hit | outcrop_hit))
  if (sum(t2_m) >= 2L) return(cand_rows[t2_m])
  cnt_hits <- if (length(lc_cnties) > 0L) unique(c(cand_rows[t2_m], cand_rows[st_strict & cnt_ok])) else cand_rows[t2_m]
  if (length(cnt_hits) >= 2L) return(cnt_hits)
  hab_fb <- if (grepl("flat[[:space:]-]*rock|forty[[:space:]-]*acre", lc_low)) cand_rows[st_strict & (loc_hit | sub_hit | grepl("flat[[:space:]-]*rock|granit|outcrop|forty[[:space:]-]*acre|hanging[[:space:]-]+rock", loc_raw))] else integer(0)
  comb <- unique(c(cnt_hits, hab_fb))
  if (length(comb) >= 2L) return(comb)
  st_hits <- cand_rows[st_strict]
  if (length(st_hits) >= 2L) st_hits else comb
}

.compute_type_pool_centroid <- function(rows_sub, X_src, S_inv_src, df, has_efa_row, type_rank, prefer_efa = TRUE) {
  if (isTRUE(prefer_efa) && any(has_efa_row[rows_sub])) {
    rows_sub <- rows_sub[has_efa_row[rows_sub]]
  }
  prim_s <- rows_sub[type_rank[rows_sub] == 2L]
  pool_s <- if (length(rows_sub) >= 3L && length(prim_s) > 0L) prim_s else rows_sub
  mu_s <- if (length(rows_sub) == 1L) {
    as.numeric(X_src[rows_sub, ])
  } else if (length(rows_sub) == 2L) {
    w_t <- ifelse(type_rank[rows_sub] == 2L, 2.0, 1.0)
    as.numeric(colSums(X_src[rows_sub, , drop = FALSE] * w_t) / sum(w_t))
  } else {
    .compute_robust_taxon_medoid(X_src[pool_s, , drop = FALSE], S_inv = S_inv_src)
  }
  list(mu = mu_s, pool = pool_s, n_eff = .count_effective_type_gatherings(df, pool_s))
}

.build_taxon_type_basionym_centroids <- function(
  df, X_mat, S_inv, active_taxa, taxa_vec, is_type_specimen, is_t1_pure,
  has_efa_row, type_rank, det_tier, is_noise_vec, auth_w,
  basionym_vec_all, gmm_cl, u_clusters, cl_centroids
) {
  G <- length(active_taxa)
  p <- ncol(X_mat)
  compute_pool_centroid <- function(rows_sub, X_src = X_mat, S_inv_src = S_inv, prefer_efa = TRUE) {
    .compute_type_pool_centroid(rows_sub, X_src, S_inv_src, df, has_efa_row, type_rank, prefer_efa = prefer_efa)
  }
  type_centroids <- matrix(0.0, nrow = G, ncol = p, dimnames = list(active_taxa, colnames(X_mat)))
  has_emp_map <- stats::setNames(rep(FALSE, G), active_taxa)
  has_emp_homo_map <- stats::setNames(rep(FALSE, G), active_taxa)
  ss_type_rows_map <- stats::setNames(vector("list", G), active_taxa)
  typical_cl_map <- stats::setNames(rep(NA_integer_, G), active_taxa)
  typical_cl_list <- stats::setNames(vector("list", G), active_taxa)
  n_eff_type_vec <- stats::setNames(numeric(G), active_taxa)
  type_anchor_rows_list <- stats::setNames(vector("list", G), active_taxa)
  basionym_entries <- list()
  for (k in seq_len(G)) {
    tx_k <- active_taxa[k]
    tx_rows <- which(taxa_vec == tx_k)
    type_rows_k <- tx_rows[is_type_specimen[tx_rows] & is_t1_pure[tx_rows]]
    ss_type_rows_k <- integer(0)
    resolve_nontype_ss_mu <- function(nt_pool) {
      gs_nt <- nt_pool[(det_tier[nt_pool] %in% c("Tier_1_Gold", "Tier_2_Silver")) & is_t1_pure[nt_pool] & !is_noise_vec[nt_pool]]
      if (any(has_efa_row[gs_nt])) gs_nt <- gs_nt[has_efa_row[gs_nt]]
      topo_k <- .resolve_locus_classicus_topotype_rows(df, if (length(gs_nt) >= 2L) gs_nt else nt_pool, tx_k)
      if (length(topo_k) >= 2L) {
        return(list(mu = .compute_robust_taxon_medoid(X_mat[topo_k, , drop = FALSE], S_inv = S_inv), n_eff = as.numeric(length(topo_k))))
      }
      gold_k <- nt_pool[(det_tier[nt_pool] == "Tier_1_Gold") & is_t1_pure[nt_pool] & !is_noise_vec[nt_pool]]
      if (any(has_efa_row[gold_k])) gold_k <- gold_k[has_efa_row[gold_k]]
      if (length(gold_k) == 0L) {
        gold_k <- nt_pool[(det_tier[nt_pool] == "Tier_1_Gold") & !is_noise_vec[nt_pool]]
        if (any(has_efa_row[gold_k])) gold_k <- gold_k[has_efa_row[gold_k]]
      }
      if (length(gold_k) > 0L) {
        max_w_k <- max(auth_w[gold_k], na.rm = TRUE)
        top_g <- gold_k[auth_w[gold_k] >= 0.85 * max_w_k]
        return(list(mu = .compute_robust_taxon_medoid(X_mat[top_g, , drop = FALSE], S_inv = S_inv), n_eff = as.numeric(max(1L, length(top_g)))))
      }
      nt_efa <- nt_pool[has_efa_row[nt_pool]]
      pool_fb <- if (length(nt_efa) > 0L) nt_efa else nt_pool
      list(mu = .compute_robust_taxon_medoid(X_mat[pool_fb, , drop = FALSE], S_inv = S_inv), n_eff = as.numeric(max(1L, length(pool_fb))))
    }
    if (length(type_rows_k) > 0L) {
      bas_k <- basionym_vec_all[type_rows_k]
      u_bas_k <- unique(bas_k[!is.na(bas_k) & nzchar(bas_k)])
      if (length(u_bas_k) == 0L) u_bas_k <- tx_k
      bas_k_list <- lapply(u_bas_k, function(bn) {
        b_rows <- type_rows_k[bas_k == bn]
        if (length(b_rows) == 0L) b_rows <- type_rows_k
        cp <- compute_pool_centroid(b_rows)
        is_homo <- all(.is_homotypic_sensu_stricto_basionym(rep(bn, length(b_rows)), rep(tx_k, length(b_rows)), df = df[b_rows, , drop = FALSE]))
        list(taxon = tx_k, basionym = bn, is_homotypic = is_homo, rows = b_rows, pool = cp$pool, n_eff = cp$n_eff, max_rank = max(type_rank[b_rows], na.rm = TRUE), mu = cp$mu)
      })
      for (be in bas_k_list) basionym_entries[[length(basionym_entries) + 1L]] <- be
      homo_idx <- which(vapply(bas_k_list, function(x) isTRUE(x$is_homotypic), logical(1L)))
      nt_clean_k <- setdiff(tx_rows[!is_noise_vec[tx_rows]], type_rows_k)
      if (length(homo_idx) >= 1L) {
        has_emp_map[tx_k] <- TRUE; has_emp_homo_map[tx_k] <- TRUE
        ss_rows <- unlist(lapply(bas_k_list[homo_idx], `[[`, "rows"), use.names = FALSE)
        cp_ss <- if (length(homo_idx) == 1L && length(bas_k_list) == 1L) bas_k_list[[1L]] else compute_pool_centroid(ss_rows)
        mu_k <- cp_ss$mu; type_anchor_rows_list[[tx_k]] <- cp_ss$pool; n_eff_type_vec[tx_k] <- cp_ss$n_eff; ss_type_rows_k <- ss_rows
      } else if (length(nt_clean_k) >= 2L) {
        has_emp_map[tx_k] <- FALSE; has_emp_homo_map[tx_k] <- FALSE
        ss_fb <- resolve_nontype_ss_mu(nt_clean_k)
        mu_k <- ss_fb$mu; type_anchor_rows_list[[tx_k]] <- integer(0); n_eff_type_vec[tx_k] <- ss_fb$n_eff; ss_type_rows_k <- integer(0)
      } else {
        has_emp_map[tx_k] <- TRUE
        cp_all <- compute_pool_centroid(type_rows_k)
        mu_k <- cp_all$mu; type_anchor_rows_list[[tx_k]] <- cp_all$pool; n_eff_type_vec[tx_k] <- cp_all$n_eff; ss_type_rows_k <- type_rows_k
      }
      ss_type_rows_map[[tx_k]] <- ss_type_rows_k
    } else {
      has_emp_map[tx_k] <- FALSE; type_anchor_rows_list[[tx_k]] <- integer(0); ss_type_rows_map[[tx_k]] <- integer(0)
      ss_fb <- resolve_nontype_ss_mu(tx_rows)
      mu_k <- ss_fb$mu; n_eff_type_vec[tx_k] <- ss_fb$n_eff
      basionym_entries[[length(basionym_entries) + 1L]] <- list(taxon = tx_k, basionym = tx_k, is_homotypic = TRUE, rows = integer(0), pool = integer(0), n_eff = n_eff_type_vec[tx_k], max_rank = 0L, mu = mu_k)
    }
    type_centroids[k, ] <- mu_k

    # Identify per-species typical GMM morphotype cluster(s) for taxon k
    if (length(u_clusters) > 0L) {
      het_type_rows_k <- setdiff(type_rows_k, ss_type_rows_k)
      valid_cl_rows <- setdiff(tx_rows[!is.na(gmm_cl[tx_rows]) & !is_noise_vec[tx_rows]], het_type_rows_k)
      if (length(valid_cl_rows) == 0L) valid_cl_rows <- tx_rows[!is.na(gmm_cl[tx_rows])]
      gold_type_cl_rows <- valid_cl_rows[(valid_cl_rows %in% ss_type_rows_k) | (det_tier[valid_cl_rows] == "Tier_1_Gold")]
      if (length(gold_type_cl_rows) >= 3L) {
        d2_gt <- rowSums((sweep(X_mat[gold_type_cl_rows, , drop = FALSE], 2L, mu_k, "-") %*% S_inv) *
                         sweep(X_mat[gold_type_cl_rows, , drop = FALSE], 2L, mu_k, "-"))
        inlier_gt <- gold_type_cl_rows[(gold_type_cl_rows %in% ss_type_rows_k) | (is.finite(d2_gt) & d2_gt <= stats::qchisq(0.975, df = max(1L, p)))]
        if (length(inlier_gt) >= 2L) gold_type_cl_rows <- inlier_gt
      }
      ref_k <- if (length(gold_type_cl_rows) >= 2L) gold_type_cl_rows else valid_cl_rows
      typ_k <- integer(0)
      if (length(ref_k) > 0L) {
        cl_mass <- tapply(auth_w[ref_k], gmm_cl[ref_k], sum, na.rm = TRUE)
        cl_mass[is.na(cl_mass)] <- 0.0
        tot_mass <- sum(cl_mass, na.rm = TRUE)
        if (tot_mass > 0.0) {
          max_mass <- max(cl_mass, na.rm = TRUE)
          top_cls <- as.integer(names(cl_mass[cl_mass >= max_mass - 1e-9]))
          if (length(top_cls) == 1L) {
            modal_cl <- top_cls[1L]
          } else {
            d2_top <- vapply(top_cls, function(cv) {
              dv <- cl_centroids[as.character(cv), ] - mu_k
              as.numeric(t(dv) %*% S_inv %*% dv)
            }, numeric(1L))
            modal_cl <- top_cls[which.min(d2_top)]
          }
          sec_cls <- as.integer(names(cl_mass[cl_mass >= 0.30 * tot_mass]))
          typ_k <- unique(c(modal_cl, sec_cls))
        }
      }
      type_cl_vals <- as.integer(stats::na.omit(gmm_cl[ss_type_rows_k]))
      if (length(type_cl_vals) > 0L) {
        if (length(ss_type_rows_k) < length(type_rows_k)) {
          typ_k <- unique(type_cl_vals)
        } else {
          typ_k <- unique(c(type_cl_vals, typ_k))
        }
      }
      if (length(typ_k) == 0L) {
        tx_cls <- sort(unique(stats::na.omit(gmm_cl[tx_rows])))
        cand_cls <- if (length(tx_cls) > 0L) tx_cls else u_clusters
        d2_cls <- vapply(cand_cls, function(cv) {
          dv <- cl_centroids[as.character(cv), ] - mu_k
          as.numeric(t(dv) %*% S_inv %*% dv)
        }, numeric(1L))
        typ_k <- cand_cls[which.min(d2_cls)]
      }
      typical_cl_map[tx_k] <- typ_k[1L]
      typical_cl_list[[tx_k]] <- typ_k
    }
  }
  list(
    type_centroids = type_centroids,
    has_emp_map = has_emp_map,
    has_emp_homo_map = has_emp_homo_map,
    ss_type_rows_map = ss_type_rows_map,
    typical_cl_map = typical_cl_map,
    typical_cl_list = typical_cl_list,
    n_eff_type_vec = n_eff_type_vec,
    type_anchor_rows_list = type_anchor_rows_list,
    basionym_entries = basionym_entries
  )
}
