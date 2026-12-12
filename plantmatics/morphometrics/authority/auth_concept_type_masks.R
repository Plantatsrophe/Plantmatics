if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/morphometrics/authority/auth_concept_type_masks.R
# Type specimen identification, concept/hybrid quarantine, and tier masks
# ==============================================================================

is_extralimital_or_conflicted_non_type <- function(df) {
  if (is.null(df) || !is.data.frame(df) || nrow(df) == 0L) {
    return(logical(0))
  }
  n <- nrow(df)
  t_info <- .identify_type_specimen_vec(df)
  is_t <- as.logical(t_info$is_type_specimen)
  is_t[is.na(is_t)] <- FALSE
  usda_st <- if ("usda_county_status" %in% names(df)) {
    tolower(trimws(as.character(df$usda_county_status)))
  } else {
    rep("", n)
  }
  usda_st[is.na(usda_st)] <- ""
  is_out <- usda_st %in% c("out_of_range", "natureserve_exotic_or_waif")
  ex_conf <- if ("exsiccatae_taxonomic_conflict" %in% names(df)) {
    raw_ec <- df$exsiccatae_taxonomic_conflict
    if (is.logical(raw_ec)) {
      !is.na(raw_ec) & raw_ec
    } else if (is.numeric(raw_ec)) {
      !is.na(raw_ec) & (raw_ec != 0)
    } else {
      tolower(trimws(as.character(raw_ec))) %in% c("true", "1", "t", "yes")
    }
  } else {
    rep(FALSE, n)
  }
  (!is_t) & (is_out | ex_conf)
}

.identify_type_specimen_vec <- function(df) {
  if (is.null(df)) {
    return(list(type_rank = integer(0), is_type_specimen = logical(0), type_status_clean = character(0)))
  }
  if (!is.data.frame(df)) {
    raw_vec <- as.character(df)
    n <- length(raw_vec)
    explicit_bool <- rep(FALSE, n)
  } else {
    n <- nrow(df)
    if (n == 0L) {
      return(list(type_rank = integer(0), is_type_specimen = logical(0), type_status_clean = character(0)))
    }
    raw_vec <- if ("type_status" %in% names(df)) {
      as.character(df$type_status)
    } else if ("typeStatus" %in% names(df)) {
      as.character(df$typeStatus)
    } else {
      rep("", n)
    }
    explicit_bool <- if ("is_type_specimen" %in% names(df)) {
      b <- as.logical(df$is_type_specimen)
      b[is.na(b)] <- FALSE
      b
    } else {
      rep(FALSE, n)
    }
  }
  raw_vec[is.na(raw_vec)] <- ""
  raw_trim <- trimws(raw_vec)
  neg_mask <- grepl("not a type|non-type|non type|false type|no type|unverified|type locality|type species|type collection", raw_trim, ignore.case = TRUE)
  prim_mask <- !neg_mask & grepl("(^|[^A-Za-z0-9_])(holotype|lectotype|neotype|epitype|isotype|isolectotype|isoneotype)s?([^A-Za-z0-9_]|$)", raw_trim, ignore.case = TRUE)
  syntype_mask <- !neg_mask & !prim_mask & grepl("(^|[^A-Za-z0-9_])(syntype|isosyntype)s?([^A-Za-z0-9_]|$)", raw_trim, ignore.case = TRUE)
  sec_mask <- !neg_mask & !prim_mask & grepl("(^|[^A-Za-z0-9_])(syntype|isosyntype|paratype|isoparatype|type|cotype)s?([^A-Za-z0-9_]|$)", raw_trim, ignore.case = TRUE)

  type_rank <- integer(n)
  type_rank[sec_mask] <- 1L
  type_rank[prim_mask] <- 2L
  fb_mask <- (type_rank == 0L) & explicit_bool & !neg_mask
  if (any(fb_mask)) {
    type_rank[fb_mask] <- 1L
  }
  is_nb_type <- prim_mask | syntype_mask
  if (is.data.frame(df) && ("species_standardized" %in% names(df)) && any(is_nb_type)) {
    sp_std <- tolower(trimws(as.character(df$species_standardized)))
    sp_ep <- sub("^[a-z]+[[:space:]]+([a-z-]+).*$", "\\1", sp_std)
    has_of_binomial <- grepl("(^|[^A-Za-z0-9_])of[[:space:]]+(packera|senecio|cineraria)[[:space:]]+[a-z]{3,}", raw_trim, ignore.case = TRUE)
    if (any(is_nb_type & has_of_binomial)) {
      of_binom <- sub("(^|.*[^A-Za-z0-9_])of[[:space:]]+((packera|senecio|cineraria)[[:space:]]+[a-z-]+).*$", "\\2", tolower(raw_trim))
      of_ep <- sub("^[a-z]+[[:space:]]+([a-z-]+).*$", "\\1", of_binom)
      stem6 <- function(s) substr(gsub("(us|a|um)$", "", s), 1L, 6L)
      dyn_equiv <- rep(FALSE, n)
      if (exists("standardize_taxon_name", mode = "function")) {
        chk_idx <- which(is_nb_type & has_of_binomial & nzchar(of_binom))
        if (length(chk_idx) > 0L) {
          resolved_of <- tolower(trimws(as.character(standardize_taxon_name(of_binom[chk_idx]))))
          dyn_equiv[chk_idx] <- !is.na(resolved_of) & nzchar(resolved_of) & (resolved_of == sp_std[chk_idx])
        }
      }
      het_mismatch <- is_nb_type & has_of_binomial & nzchar(sp_ep) & nzchar(of_ep) &
        (sp_ep != of_ep) & (stem6(sp_ep) != stem6(of_ep)) & !dyn_equiv
      is_nb_type[het_mismatch] <- FALSE
    }
  }
  if (is.data.frame(df)) {
    is_nov_tp <- rep(FALSE, n)
    if ("concept_synonymy_status" %in% names(df)) is_nov_tp <- is_nov_tp | (!is.na(df$concept_synonymy_status) & trimws(as.character(df$concept_synonymy_status)) == "Putative_Novel_Query")
    if ("species_standardized" %in% names(df)) is_nov_tp <- is_nov_tp | (!is.na(df$species_standardized) & grepl("^Packera[[:space:]]+sp\\.?[[:space:]]+nov\\.?$", trimws(as.character(df$species_standardized)), ignore.case = TRUE))
    if (any(is_nov_tp, na.rm = TRUE)) { type_rank[is_nov_tp] <- 0L; is_nb_type[is_nov_tp] <- FALSE }
  }
  clean_lbl <- ifelse(type_rank >= 1L & nzchar(raw_trim), raw_trim, ifelse(type_rank >= 1L, "TYPE", "None"))
  list(
    type_rank = as.integer(type_rank),
    is_type_specimen = as.logical(type_rank >= 1L),
    is_name_bearing_type = as.logical(is_nb_type),
    type_status_clean = as.character(clean_lbl)
  )
}

# Identify non-type open-nomenclature (cf./aff./?/s.l.) or two-epithet hybrid formulas.
.identify_open_or_hybrid_concept_mask <- function(df) {
  n <- if (is.null(df)) 0L else nrow(df)
  if (n == 0L) return(logical(0))
  res <- rep(FALSE, n)
  if ("is_open_or_hybrid_concept" %in% names(df)) {
    v_oh <- df$is_open_or_hybrid_concept
    if (is.logical(v_oh)) {
      res <- res | (!is.na(v_oh) & v_oh)
    } else if (is.numeric(v_oh) || is.integer(v_oh)) {
      res <- res | (!is.na(v_oh) & v_oh != 0)
    } else {
      sv <- tolower(trimws(as.character(v_oh)))
      res <- res | (!is.na(sv) & (sv %in% c("1", "true", "t", "yes")))
    }
  }
  if ("concept_synonymy_status" %in% names(df)) {
    cs <- trimws(as.character(df$concept_synonymy_status))
    res <- res | (!is.na(cs) & (cs %in% c("Open_Nomenclature", "Hybrid_Formula")))
  }
  # Match two-epithet hybrid formulas without flagging single-epithet nothospecies (e.g. Packera ×memmingeri).
  hyb_pat <- "[A-Z][a-z]+[[:space:]]+[a-z][a-z-]+([[:space:]]*×|[[:space:]]+[xX][[:space:]]+)([A-Z][a-z]*\\.?[[:space:]]+)?[a-z][a-z-]+"
  open_pat <- "(^|[[:space:][:punct:]])(cf|aff|vel[[:space:]]+aff)\\.?($|[[:space:][:punct:]])|\\?|sensu[[:space:]]+lato|(^|[[:space:][:punct:]])s\\.l\\.($|[[:space:][:punct:]])|putative[[:space:]]+hybrid|hybrid[[:space:]]+(with|between)|intermediate[[:space:]]+(between|toward)|intergrade[[:space:]]+with"
  for (col_nm in intersect(c("verbatim_taxon_concept", "species_raw", "scientificName", "identificationQualifier", "verbatimIdentification", "identificationRemarks"), names(df))) {
    txt <- trimws(as.character(df[[col_nm]]))
    ok <- !is.na(txt) & nzchar(txt)
    if (!any(ok)) next
    hit_hyb <- grepl(hyb_pat, txt[ok])
    hit_open <- grepl(open_pat, txt[ok], ignore.case = TRUE)
    res[ok] <- res[ok] | hit_hyb | hit_open
  }
  res
}

# Identify non-type vouchers mapped from a heterotypic synonym rather than sensu stricto concept.
.is_heterotypic_synonym_mask <- function(df) {
  n <- if (is.null(df)) 0L else nrow(df)
  if (n == 0L || !("concept_synonymy_status" %in% names(df))) return(rep(FALSE, n))
  cs <- trimws(as.character(df$concept_synonymy_status))
  !is.na(cs) & (cs == "Heterotypic_Synonym")
}

.is_reassigned_passive_mask <- function(df) {
  n <- if (is.null(df) || !is.data.frame(df)) 0L else nrow(df)
  if (n == 0L) return(logical(0))
  res <- rep(FALSE, n)
  if ("determiner_tier" %in% names(df)) {
    dt <- tolower(trimws(as.character(df$determiner_tier)))
    res <- res | (!is.na(dt) & dt == "reassigned_passive")
  }
  if ("is_reassigned_inbound" %in% names(df)) {
    ri <- df$is_reassigned_inbound
    if (is.logical(ri)) res <- res | (!is.na(ri) & ri)
    else if (is.numeric(ri) || is.integer(ri)) res <- res | (!is.na(ri) & ri != 0)
    else res <- res | (tolower(trimws(as.character(ri))) %in% c("1", "1.0", "true", "t", "yes"))
  }
  res
}

.standardize_determiner_tier_vec <- function(df) {
  n <- nrow(df)
  if (n == 0L) return(character(0))
  raw <- if ("determiner_tier" %in% names(df)) as.character(df$determiner_tier) else rep("Tier_3_Bronze", n)
  raw[is.na(raw) | !nzchar(trimws(raw))] <- "Tier_3_Bronze"
  out <- rep("Tier_3_Bronze", n)
  out[grepl("tier_?2|silver", raw, ignore.case = TRUE)] <- "Tier_2_Silver"
  out[grepl("tier_?[01]([^b[:alnum:]]|$)|gold|type", raw, ignore.case = TRUE)] <- "Tier_1_Gold"
  out[grepl("tier_?1b|author_hypothesis", raw, ignore.case = TRUE)] <- "Tier_1b_Author_Hypothesis"
  t_info <- .identify_type_specimen_vec(df)
  # Quarantine non-type open-nomenclature and hybrid-formula sheets to Tier_3_Bronze.
  is_open_hyb <- .identify_open_or_hybrid_concept_mask(df)
  if (any(is_open_hyb & !t_info$is_type_specimen)) {
    out[is_open_hyb & !t_info$is_type_specimen] <- "Tier_3_Bronze"
  }
  if (any(t_info$is_type_specimen)) {
    out[t_info$is_type_specimen] <- "Tier_1_Gold"
  }
  is_reass <- .is_reassigned_passive_mask(df) & !t_info$is_type_specimen
  if (any(is_reass)) {
    out[is_reass] <- "Reassigned_Passive"
  }
  out
}

.norm_state_code_auth <- function(st_vec) {
  s <- tolower(gsub("[^[:alpha:][:space:]]", "", trimws(as.character(st_vec))))
  s <- gsub("[[:space:]]+", " ", s); s[is.na(s)] <- ""
  st_map <- c(
    "alabama"="al", "arkansas"="ar", "connecticut"="ct", "delaware"="de", "district of columbia"="dc",
    "florida"="fl", "georgia"="ga", "illinois"="il", "indiana"="in", "iowa"="ia", "kansas"="ks",
    "kentucky"="ky", "louisiana"="la", "maine"="me", "maryland"="md", "massachusetts"="ma",
    "michigan"="mi", "minnesota"="mn", "mississippi"="ms", "missouri"="mo", "nebraska"="ne",
    "new hampshire"="nh", "new jersey"="nj", "new york"="ny", "north carolina"="nc", "north dakota"="nd",
    "ohio"="oh", "oklahoma"="ok", "pennsylvania"="pa", "rhode island"="ri", "south carolina"="sc",
    "south dakota"="sd", "tennessee"="tn", "texas"="tx", "vermont"="vt", "virginia"="va",
    "west virginia"="wv", "wisconsin"="wi", "ontario"="on", "quebec"="qc", "new brunswick"="nb", "nova scotia"="ns"
  )
  hit <- s %in% names(st_map)
  if (any(hit)) s[hit] <- unname(st_map[s[hit]])
  s
}

.compute_regional_gold_uncovered_mask <- function(df, idx_tx, is_gold_local, cell_km = 50.0) {
  m <- length(idx_tx)
  if (m == 0L || is.null(df) || !is.data.frame(df)) return(logical(0))
  if (!any(is_gold_local)) return(rep(TRUE, m))
  sub_d <- df[idx_tx, , drop = FALSE]
  lat <- if ("decimalLatitude" %in% names(sub_d)) suppressWarnings(as.numeric(sub_d$decimalLatitude)) else rep(NA_real_, m)
  lon <- if ("decimalLongitude" %in% names(sub_d)) suppressWarnings(as.numeric(sub_d$decimalLongitude)) else rep(NA_real_, m)
  is_cent <- if ("is_centroid_or_inst_coord" %in% names(sub_d)) {
    rc <- sub_d$is_centroid_or_inst_coord
    if (is.logical(rc)) !is.na(rc) & rc else if (is.numeric(rc)) !is.na(rc) & (rc != 0) else tolower(trimws(as.character(rc))) %in% c("true", "t", "1", "yes")
  } else rep(FALSE, m)
  has_geo <- is.finite(lat) & is.finite(lon) & (abs(lat) <= 90.0) & (abs(lon) <= 180.0) & !(lat == 0.0 & lon == 0.0) & !is_cent
  dlat <- max(0.05, as.numeric(cell_km) / 111.0)
  dlon <- pmax(0.05, as.numeric(cell_km) / pmax(20.0, 111.0 * cos(ifelse(has_geo, lat, 0.0) * pi / 180.0)))
  cell_k <- ifelse(has_geo, paste0(floor(lat / dlat), ":", floor(lon / dlon)), "")
  st_raw <- if ("stateProvince" %in% names(sub_d)) sub_d$stateProvince else if ("state" %in% names(sub_d)) sub_d$state else rep("", m)
  st_k <- .norm_state_code_auth(st_raw)
  gold_cells <- unique(cell_k[is_gold_local & nzchar(cell_k)])
  gold_states <- unique(st_k[is_gold_local & nzchar(st_k)])
  gold_geo <- which(is_gold_local & has_geo)
  far_from_gold <- rep(TRUE, m)
  if (length(gold_geo) > 0L && any(has_geo)) {
    g_lat <- lat[gold_geo]; g_lon <- lon[gold_geo]
    for (ii in which(has_geo)) {
      dy_km <- (lat[ii] - g_lat) * 111.32
      dx_km <- (lon[ii] - g_lon) * 111.32 * cos(0.5 * (lat[ii] + g_lat) * pi / 180.0)
      far_from_gold[ii] <- min(sqrt(dx_km^2 + dy_km^2)) > as.numeric(cell_km)
    }
  }
  ifelse(
    nzchar(cell_k), !(cell_k %in% gold_cells) & far_from_gold,
    ifelse(nzchar(st_k), !(st_k %in% gold_states), FALSE)
  )
}

.resolve_authority_taxon_vec <- function(df, taxon_col = "species_standardized") {
  n <- nrow(df)
  if (n == 0L) return(character(0))
  cand_cols <- unique(c(taxon_col, "species_standardized", "grouping_col", "scientificName", "species_raw"))
  chosen_col <- NULL
  for (cc in cand_cols) {
    if (!is.null(cc) && nzchar(cc) && (cc %in% names(df))) {
      vals <- trimws(as.character(df[[cc]]))
      if (any(!is.na(vals) & nzchar(vals))) {
        chosen_col <- cc
        break
      }
    }
  }
  if (is.null(chosen_col)) return(rep("Unassigned_Packera", n))
  tx <- trimws(as.character(df[[chosen_col]]))
  if (chosen_col %in% c("species_standardized", "scientificName", "species_raw") && !any(grepl("^Morphotype_K|^Ecotype_", tx[!is.na(tx)]))) {
    if (exists("standardize_taxon_name", mode = "function")) {
      std_tx <- as.character(standardize_taxon_name(tx))
      tx <- ifelse(!is.na(std_tx) & nzchar(std_tx), std_tx, tx)
    } else if (exists("standardize_packera_taxon", mode = "function")) {
      tx <- as.character(standardize_packera_taxon(tx))
    }
  }
  tx[is.na(tx) | !nzchar(tx) | tolower(tx) == "unknown"] <- "Unassigned_Packera"
  tx
}

.identify_tier1_pure_mask <- function(df) {
  n <- nrow(df)
  if (n == 0L) return(logical(0))
  if ("morph_tier_source" %in% names(df)) {
    mts <- trimws(as.character(df$morph_tier_source))
    is_t1 <- is.na(mts) | !nzchar(mts) | !(mts %in% c("Cauline_Only_Fallback", "Transitional_Passive", "No_Leaves"))
  } else {
    is_t1 <- rep(TRUE, n)
  }
  is_t1[is.na(is_t1)] <- FALSE
  if ("is_contour_outlier" %in% names(df)) {
    out_flag <- as.logical(df$is_contour_outlier)
    out_flag[is.na(out_flag)] <- FALSE
    if (sum(is_t1 & !out_flag) >= 2L) is_t1 <- is_t1 & !out_flag
  }
  is_t1
}

.discover_numeric_sorted_cols <- function(nms, pattern) {
  hits <- grep(pattern, nms, value = TRUE)
  if (length(hits) <= 1L) return(hits)
  nums <- suppressWarnings(as.integer(gsub("[^0-9]", "", hits)))
  hits[order(nums, hits)]
}
