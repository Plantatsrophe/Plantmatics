if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/figures/synth_plates/step07_delimited_range_maps.R
# 300-DPI PNG-Only Equal-Area Range Map Plates & Comparative Atlas for Newly
# Delimited Novel Taxa, Resurrected Historical Names, and Untypified Segregates:
#   - Per-taxon 2-panel plate (`Figure_Range_Map_<Taxon_Slug>.png`):
#       Panel A: EPSG:5070 / Global LAEA Equal-Area distribution with continental
#                locator inset, purified parent backdrop, IUCN EOO convex hull,
#                shaded county polygons for ungeoreferenced recruits, and
#                provenance-tiered symbols (types strictly on published concepts).
#       Panel B: Ecological contrast (parent vs delimited taxon) & pre/post IUCN
#                EOO/AOO + NatureServe G-rank scorecard.
#   - Campaign atlas (`Figure_Delimited_Taxa_Range_Atlas.png`), auto-faceted when
#     > 4 taxa are present. Auto-generalizes coordinates to 0.1 deg when IUCN
#     CR/EN (G1/G2) or sensitive locality flag is active.
# Pure POSIX ERE compliant (zero Perl escapes); zero PDF figure outputs.
# ==============================================================================

if (!exists("save_packera_png_300", mode = "function") && file.exists("plantmatics/figures/shared/theme_plantmatics_pub.R")) {
  source("plantmatics/figures/shared/theme_plantmatics_pub.R")
}
if (!exists("build_global_projected_basemap_gg", mode = "function") && file.exists("plantmatics/figures/shared/basemap_global_adaptive.R")) {
  source("plantmatics/figures/shared/basemap_global_adaptive.R")
}
if (!exists("plantmatics_par_lapply", mode = "function") && file.exists("plantmatics/core/r_bridge/db_r_env_parallel.R")) {
  source("plantmatics/core/r_bridge/db_r_env_parallel.R")
}

.RM_STATE_MAP <- c(
  al = "alabama", ak = "alaska", az = "arizona", ar = "arkansas", ca = "california",
  co = "colorado", ct = "connecticut", de = "delaware", fl = "florida", ga = "georgia",
  id = "idaho", il = "illinois", "in" = "indiana", ia = "iowa", ks = "kansas",
  ky = "kentucky", la = "louisiana", me = "maine", md = "maryland", ma = "massachusetts",
  mi = "michigan", mn = "minnesota", ms = "mississippi", mo = "missouri", mt = "montana",
  ne = "nebraska", nv = "nevada", nh = "new hampshire", nj = "new jersey", nm = "new mexico",
  ny = "new york", nc = "north carolina", nd = "north dakota", oh = "ohio", ok = "oklahoma",
  or = "oregon", pa = "pennsylvania", ri = "rhode island", sc = "south carolina",
  sd = "south dakota", tn = "tennessee", tx = "texas", ut = "utah", vt = "vermont",
  va = "virginia", wa = "washington", wv = "west virginia", wi = "wisconsin", wy = "wyoming",
  dc = "district of columbia"
)

.rm_nz <- function(x) {
  s <- trimws(as.character(x)); s[is.na(s) | toupper(s) %in% c("NA", "NAN", "NONE", "NULL")] <- ""; s
}
.rm_parse_set <- function(txt) {
  s <- .rm_nz(txt); if (!nzchar(s)) return(character(0))
  v <- trimws(unlist(strsplit(s, "[;|,]+"))); unique(v[nzchar(v)])
}
.rm_slug <- function(x) {
  s <- gsub("[^A-Za-z0-9]+", "_", .rm_nz(x))
  s <- gsub("^_+|_+$", "", s)
  if (nzchar(s)) s else "delimited_taxon"
}
.rm_bool <- function(df, col, n) {
  if (!(col %in% names(df))) return(rep(FALSE, n))
  v <- df[[col]]
  if (is.logical(v)) return(!is.na(v) & v)
  if (is.numeric(v)) return(is.finite(v) & v != 0)
  tolower(.rm_nz(v)) %in% c("1", "true", "t", "yes", "y")
}

.rm_wrap_lines <- function(txt, width = 64L) {
  s <- .rm_nz(txt)
  if (!nzchar(s)) return("")
  paste(strwrap(s, width = as.integer(width)), collapse = "\n")
}

.rm_county_keys <- function(st_vec, cty_vec) {
  st <- tolower(.rm_nz(st_vec)); ct <- tolower(.rm_nz(cty_vec))
  st_exp <- ifelse(st %in% names(.RM_STATE_MAP), unname(.RM_STATE_MAP[st]), st)
  ct_cln <- gsub("[[:space:]]+(county|parish|borough|city|co\\.?)$", "", ct)
  ct_cln <- trimws(gsub("[^a-z0-9 ]+", "", ct_cln))
  ok <- nzchar(st_exp) & nzchar(ct_cln)
  out <- rep("", length(st))
  out[ok] <- paste0(st_exp[ok], ",", ct_cln[ok])
  out
}

.rm_build_county_sf <- function(keys_hi, keys_rev, target_crs) {
  all_k <- unique(c(keys_hi, keys_rev)); all_k <- all_k[nzchar(all_k)]
  if (length(all_k) == 0L || !requireNamespace("sf", quietly = TRUE) || !requireNamespace("maps", quietly = TRUE)) {
    return(NULL)
  }
  tryCatch({
    old_s2 <- suppressMessages(sf::sf_use_s2(FALSE))
    on.exit(suppressMessages(sf::sf_use_s2(old_s2)), add = TRUE)
    cty_sf <- sf::st_as_sf(maps::map("county", plot = FALSE, fill = TRUE))
    cty_sf <- if (is.na(sf::st_crs(cty_sf))) sf::st_set_crs(cty_sf, 4326L) else sf::st_transform(cty_sf, 4326L)
    id_norm <- tolower(trimws(as.character(cty_sf$ID)))
    keep <- id_norm %in% all_k
    if (!any(keep)) return(NULL)
    sub_sf <- suppressWarnings(sf::st_make_valid(cty_sf[keep, , drop = FALSE]))
    sub_sf$county_tier <- ifelse(id_norm[keep] %in% keys_hi, "High_Confidence_County", "Review_County")
    suppressWarnings(sf::st_transform(sub_sf, target_crs))
  }, error = function(e) NULL)
}

.rm_build_eoo_hull_sf <- function(lon_v, lat_v, target_crs) {
  ok <- is.finite(lon_v) & is.finite(lat_v)
  if (sum(ok) < 3L || !requireNamespace("sf", quietly = TRUE)) return(NULL)
  tryCatch({
    pts <- unique(data.frame(lon = round(lon_v[ok], 5), lat = round(lat_v[ok], 5)))
    if (nrow(pts) < 3L) return(NULL)
    p_sf <- sf::st_transform(sf::st_as_sf(pts, coords = c("lon", "lat"), crs = 4326L), target_crs)
    h_geom <- sf::st_convex_hull(sf::st_union(p_sf))
    sf::st_sf(id = "EOO", geometry = h_geom)
  }, error = function(e) NULL)
}

.rm_build_patch_clusters_sf <- function(lon_v, lat_v, target_crs) {
  ok <- is.finite(lon_v) & is.finite(lat_v)
  if (!any(ok) || !requireNamespace("sf", quietly = TRUE)) return(NULL)
  tryCatch({
    pts <- unique(data.frame(lon = round(lon_v[ok], 5), lat = round(lat_v[ok], 5)))
    if (nrow(pts) == 0L) return(NULL)
    p_sf <- sf::st_transform(sf::st_as_sf(pts, coords = c("lon", "lat"), crs = 4326L), target_crs)
    bb <- sf::st_bbox(p_sf)
    span_m <- max(as.numeric(bb["xmax"] - bb["xmin"]), as.numeric(bb["ymax"] - bb["ymin"]), 10000.0)
    buf_m <- max(5000.0, min(14000.0, 0.025 * span_m))
    sf::st_sf(id = "PATCHES", geometry = sf::st_union(sf::st_buffer(p_sf, dist = buf_m)))
  }, error = function(e) NULL)
}

.rm_pick_eco_axis <- function(df, idx_par, idx_tgt) {
  cands <- c(
    "elevation_m", "fine_soil_ph", "fine_bedrock_depth_cm", "fine_rock_outcrop_prob",
    "fine_soil_sand", "soil_ca_mg_molar_ratio", "bio1_temp_mean", "bio12_precip_annual", "PC1"
  )
  avail <- intersect(cands, names(df))
  best_col <- ""; best_eff <- -1.0
  for (cl in avail) {
    v0 <- suppressWarnings(as.numeric(df[[cl]][idx_par])); v0 <- v0[is.finite(v0)]
    v1 <- suppressWarnings(as.numeric(df[[cl]][idx_tgt])); v1 <- v1[is.finite(v1)]
    if (length(v0) < 2L || length(v1) < 1L) next
    sp_sd <- stats::sd(c(v0, v1))
    if (!is.finite(sp_sd) || sp_sd <= 1e-6) next
    eff <- abs(stats::median(v1) - stats::median(v0)) / sp_sd
    if (eff > best_eff) { best_eff <- eff; best_col <- cl }
  }
  best_col
}

render_single_delimited_range_plate_png <- function(
  master_df, concept_row, queue_sub, iucn_row, out_png
) {
  if (!requireNamespace("ggplot2", quietly = TRUE) || !exists("save_packera_png_300", mode = "function")) {
    return(invisible(NULL))
  }
  n <- nrow(master_df)
  cat_v <- .rm_nz(master_df$catalogNumber)
  sp_v <- if ("species_standardized" %in% names(master_df)) .rm_nz(master_df$species_standardized) else rep("", n)
  lat_v <- if ("decimalLatitude" %in% names(master_df)) suppressWarnings(as.numeric(master_df$decimalLatitude)) else rep(NA_real_, n)
  lon_v <- if ("decimalLongitude" %in% names(master_df)) suppressWarnings(as.numeric(master_df$decimalLongitude)) else rep(NA_real_, n)
  cent_v <- .rm_bool(master_df, "is_centroid_or_inst_coord", n)
  sens_v <- .rm_bool(master_df, "is_sensitive_locality", n)
  geo_ok <- is.finite(lat_v) & is.finite(lon_v) & abs(lat_v) <= 90.0 & abs(lon_v) <= 180.0 & !(abs(lat_v) < 1e-4 & abs(lon_v) < 1e-4) & !cent_v

  t_lbl <- .rm_nz(concept_row$target_taxon_label[1L])
  f_nm <- .rm_nz(concept_row$formal_or_provisional_name[1L]); if (!nzchar(f_nm)) f_nm <- t_lbl
  par_sp <- .rm_nz(concept_row$parent_species[1L])
  verd <- .rm_nz(concept_row$taxonomic_verdict[1L])
  is_pub <- isTRUE(as.logical(concept_row$is_published_name[1L]))
  anc_cats <- .rm_parse_set(concept_row$anchor_catalog_numbers[1L])
  typ_cats <- if ("type_catalog_numbers" %in% names(concept_row)) .rm_parse_set(concept_row$type_catalog_numbers[1L]) else character(0)
  anc_cats <- unique(c(anc_cats, typ_cats))

  q_hi <- if (is.data.frame(queue_sub) && nrow(queue_sub) > 0L) queue_sub[queue_sub$annotation_tier == "High_Confidence_Annotation_Reassign", , drop = FALSE] else data.frame()
  q_rev <- if (is.data.frame(queue_sub) && nrow(queue_sub) > 0L) queue_sub[queue_sub$annotation_tier != "High_Confidence_Annotation_Reassign", , drop = FALSE] else data.frame()
  hi_cats <- if (nrow(q_hi) > 0L) unique(.rm_nz(q_hi$catalogNumber)) else character(0)
  rev_cats <- if (nrow(q_rev) > 0L) unique(.rm_nz(q_rev$catalogNumber)) else character(0)

  idx_anc <- which(cat_v %in% anc_cats)
  idx_hi <- which(cat_v %in% hi_cats)
  idx_rev <- which(cat_v %in% rev_cats)
  idx_par <- which(sp_v == par_sp & !(cat_v %in% c(anc_cats, hi_cats)))

  req_redact <- FALSE
  if (is.data.frame(iucn_row) && nrow(iucn_row) > 0L && "requires_locality_redaction" %in% names(iucn_row)) {
    req_redact <- isTRUE(as.logical(iucn_row$requires_locality_redaction[1L]))
  }
  req_redact <- req_redact || any(sens_v[c(idx_anc, idx_hi, idx_rev)])

  # Prepare georeferenced occurrence layers (generalize to 0.1 deg when CR/EN or sensitive)
  mk_pts <- function(idxs, tier_lbl) {
    g <- idxs[geo_ok[idxs]]
    if (length(g) == 0L) return(data.frame(decimalLongitude = numeric(0), decimalLatitude = numeric(0), tier = character(0), is_type = logical(0), stringsAsFactors = FALSE))
    lo <- lon_v[g]; la <- lat_v[g]
    if (req_redact && tier_lbl != "Parent_Sensu_Stricto") { lo <- round(lo, 1); la <- round(la, 1) }
    data.frame(decimalLongitude = lo, decimalLatitude = la, tier = rep(tier_lbl, length(g)),
               is_type = (cat_v[g] %in% typ_cats), stringsAsFactors = FALSE)
  }
  pts_par <- mk_pts(idx_par, "Parent_Sensu_Stricto")
  pts_anc <- mk_pts(idx_anc, "Seed_Anchor")
  pts_hi <- mk_pts(idx_hi, "High_Confidence_Recruit")
  pts_rev <- mk_pts(idx_rev, "Manual_Review_Candidate")
  pts_ver <- rbind(pts_anc, pts_hi)
  pts_all <- rbind(pts_par, pts_anc, pts_hi, pts_rev)

  # Ungeoreferenced anchor-county recruits for county polygon shading
  cty_hi_k <- if (nrow(q_hi) > 0L) {
    ug <- q_hi$spatial_gate_status %in% c("Ungeoreferenced_Anchor_County", "Ungeoreferenced_County_Only", "Allopatric_Anchor_County_Verified")
    if (any(ug)) unique(.rm_county_keys(q_hi$stateProvince[ug], q_hi$county[ug])) else character(0)
  } else character(0)
  cty_rev_k <- if (nrow(q_rev) > 0L) {
    ug <- q_rev$spatial_gate_status %in% c("Ungeoreferenced_Anchor_County", "Ungeoreferenced_County_Only", "Allopatric_Anchor_County_Verified")
    if (any(ug)) unique(.rm_county_keys(q_rev$stateProvince[ug], q_rev$county[ug])) else character(0)
  } else character(0)

  m_ctx <- build_global_projected_basemap_gg(
    if (nrow(pts_all) > 0L) pts_all$decimalLongitude else c(-95, -75),
    if (nrow(pts_all) > 0L) pts_all$decimalLatitude else c(30, 44)
  )
  p_map <- m_ctx$plot

  cty_sf <- if (isTRUE(m_ctx$projected)) .rm_build_county_sf(cty_hi_k, cty_rev_k, m_ctx$crs) else NULL
  if (!is.null(cty_sf) && nrow(cty_sf) > 0L) {
    hi_sf <- cty_sf[cty_sf$county_tier == "High_Confidence_County", , drop = FALSE]
    rv_sf <- cty_sf[cty_sf$county_tier == "Review_County", , drop = FALSE]
    if (nrow(hi_sf) > 0L) p_map <- p_map + ggplot2::geom_sf(data = hi_sf, fill = "#E69F00", alpha = 0.28, color = "#B45309", linewidth = 0.40)
    if (nrow(rv_sf) > 0L) p_map <- p_map + ggplot2::geom_sf(data = rv_sf, fill = "#CC79A7", alpha = 0.14, color = "#9D174D", linewidth = 0.35, linetype = "dashed")
  }

  hab_arch <- if ("habitat_archetype" %in% names(concept_row) && nzchar(.rm_nz(concept_row$habitat_archetype[1L]))) {
    .rm_nz(concept_row$habitat_archetype[1L])
  } else if (is.data.frame(iucn_row) && nrow(iucn_row) > 0L && "habitat_archetype" %in% names(iucn_row) && nzchar(.rm_nz(iucn_row$habitat_archetype[1L]))) {
    .rm_nz(iucn_row$habitat_archetype[1L])
  } else "Zonal_Matrix_Continuum"
  is_frag_arch <- hab_arch %in% c("Azonal_Outcrop_Archipelago", "Riparian_Hydro_Corridor", "Azonal_Wetland_Seep_Fen")

  hull_sf <- if (isTRUE(m_ctx$projected) && nrow(pts_ver) >= 3L) .rm_build_eoo_hull_sf(pts_ver$decimalLongitude, pts_ver$decimalLatitude, m_ctx$crs) else NULL
  patch_sf <- if (is_frag_arch && isTRUE(m_ctx$projected) && nrow(pts_ver) >= 1L) .rm_build_patch_clusters_sf(pts_ver$decimalLongitude, pts_ver$decimalLatitude, m_ctx$crs) else NULL
  if (!is.null(patch_sf)) {
    p_map <- p_map + ggplot2::geom_sf(data = patch_sf, fill = "#D55E00", alpha = 0.24, color = "#B45309", linewidth = 0.45)
  }
  if (!is.null(hull_sf)) {
    p_map <- p_map + ggplot2::geom_sf(
      data = hull_sf,
      fill = if (is_frag_arch) NA else "#D55E00",
      alpha = if (is_frag_arch) 0.75 else 0.14,
      color = "#D55E00",
      linewidth = if (is_frag_arch) 0.55 else 0.70,
      linetype = "dashed"
    )
  }

  p_proj <- project_global_lonlat_points_r(pts_all, m_ctx)
  tier_lvls <- c("Parent_Sensu_Stricto", "Seed_Anchor", "High_Confidence_Recruit", "Manual_Review_Candidate")
  tier_lbls <- c("Parent sensu stricto", "Seed / Type Anchor", "High-Confidence Recruit", "Manual / Disjunct Review")
  tier_cols <- c(Parent_Sensu_Stricto = "#94A3B8", Seed_Anchor = "#0072B2", High_Confidence_Recruit = "#D55E00", Manual_Review_Candidate = "#CC79A7")
  tier_shps <- c(Parent_Sensu_Stricto = 1L, Seed_Anchor = 17L, High_Confidence_Recruit = 16L, Manual_Review_Candidate = 5L)

  if (nrow(p_proj) > 0L) {
    p_proj$tier <- factor(p_proj$tier, levels = tier_lvls)
    p_bg <- p_proj[p_proj$tier == "Parent_Sensu_Stricto", , drop = FALSE]
    p_fg <- p_proj[p_proj$tier != "Parent_Sensu_Stricto", , drop = FALSE]
    if (nrow(p_bg) > 0L) {
      p_map <- p_map + ggplot2::geom_point(data = p_bg, ggplot2::aes(x = .data$map_x, y = .data$map_y, color = .data$tier, shape = .data$tier), size = 1.8, alpha = 0.55)
    }
    if (nrow(p_fg) > 0L) {
      p_map <- p_map + ggplot2::geom_point(data = p_fg, ggplot2::aes(x = .data$map_x, y = .data$map_y, color = .data$tier, shape = .data$tier), size = 2.9, alpha = 0.92, stroke = 0.85)
    }
    p_typ <- p_proj[p_proj$is_type, , drop = FALSE]
    if (nrow(p_typ) > 0L) {
      p_map <- p_map +
        ggplot2::geom_point(data = p_typ, ggplot2::aes(x = .data$map_x, y = .data$map_y), shape = 21L, size = 5.4, fill = NA, color = "#B45309", stroke = 1.2) +
        ggplot2::geom_point(data = p_typ, ggplot2::aes(x = .data$map_x, y = .data$map_y), shape = 21L, size = 3.2, fill = "#F59E0B", color = "#1E293B", stroke = 0.7)
    }
  }

  n_cty_hi <- length(cty_hi_k[nzchar(cty_hi_k)])
  n_typ_plotted <- sum(pts_all$is_type)
  typ_tag <- if (n_typ_plotted > 0L) sprintf(" | %s: %d", if (is_pub) "Type" else "Designated Type [ined.]", n_typ_plotted) else ""
  title_a <- .rm_wrap_lines(sprintf("A. Verified Range & Herbarium Recruitment: %s", f_nm), width = 62L)
  sub_a <- .rm_wrap_lines(sprintf(
    "CRS: %s | Anchors: %d | High-Conf. Recruits: %d (county-only: %d) | Review: %d%s%s",
    m_ctx$crs_spec$crs_label, length(idx_anc), nrow(q_hi), n_cty_hi, nrow(q_rev), typ_tag,
    if (req_redact) " | [LOCALITY GENERALIZED 0.1 DEG: IUCN CR/EN OR SENSITIVE]" else ""
  ), width = 82L)
  p_map <- p_map +
    ggplot2::scale_color_manual(name = "Voucher Provenance", values = tier_cols, breaks = tier_lvls, labels = tier_lbls, drop = FALSE) +
    ggplot2::scale_shape_manual(name = "Voucher Provenance", values = tier_shps, breaks = tier_lvls, labels = tier_lbls, drop = FALSE) +
    ggplot2::guides(
      color = ggplot2::guide_legend(nrow = 2L, byrow = TRUE),
      shape = ggplot2::guide_legend(nrow = 2L, byrow = TRUE)
    ) +
    ggplot2::labs(title = title_a, subtitle = sub_a, x = NULL, y = NULL) +
    theme_plantmatics_pub(base_size = 9.5) +
    ggplot2::theme(legend.position = "bottom", legend.box = "vertical", axis.text = ggplot2::element_text(size = 7.5), plot.title = ggplot2::element_text(size = 10.5, lineheight = 1.15), plot.subtitle = ggplot2::element_text(size = 8.4, lineheight = 1.15))

  # Attach continental locator inset for North American Albers maps when available
  if (identical(m_ctx$crs_spec$region_code, "north_america") && exists("attach_continental_locator_inset_gg", mode = "function") &&
      exists("resolve_map_framing_ll", mode = "function") && nrow(pts_all) > 0L) {
    fr_in <- resolve_map_framing_ll(pts_all$decimalLongitude, pts_all$decimalLatitude)
    fr_in$is_narrow_endemic <- TRUE
    p_map <- tryCatch(attach_continental_locator_inset_gg(p_map, fr_in, target_crs = 5070L, lon_all = pts_all$decimalLongitude, lat_all = pts_all$decimalLatitude), error = function(e) p_map)
  }

  # Panel B: Ecological envelope contrast + Pre/Post-Recruitment IUCN Scorecard
  eco_col <- .rm_pick_eco_axis(master_df, idx_par, c(idx_anc, idx_hi))
  iucn_pre_eoo <- if (is.data.frame(iucn_row) && nrow(iucn_row) > 0L && "pre_eoo_km2" %in% names(iucn_row)) as.numeric(iucn_row$pre_eoo_km2[1L]) else NA_real_
  iucn_post_eoo <- if (is.data.frame(iucn_row) && nrow(iucn_row) > 0L && "post_eoo_km2" %in% names(iucn_row)) as.numeric(iucn_row$post_eoo_km2[1L]) else NA_real_
  iucn_pre_aoo <- if (is.data.frame(iucn_row) && nrow(iucn_row) > 0L && "pre_aoo_km2" %in% names(iucn_row)) as.numeric(iucn_row$pre_aoo_km2[1L]) else NA_real_
  iucn_post_aoo <- if (is.data.frame(iucn_row) && nrow(iucn_row) > 0L && "post_aoo_km2" %in% names(iucn_row)) as.numeric(iucn_row$post_aoo_km2[1L]) else NA_real_
  iucn_cat <- if (is.data.frame(iucn_row) && nrow(iucn_row) > 0L && "iucn_preliminary_category" %in% names(iucn_row)) .rm_nz(iucn_row$iucn_preliminary_category[1L]) else "DD"
  ns_grk <- if (is.data.frame(iucn_row) && nrow(iucn_row) > 0L && "natureserve_g_rank_est" %in% names(iucn_row)) .rm_nz(iucn_row$natureserve_g_rank_est[1L]) else "GU"
  st_list <- if (is.data.frame(iucn_row) && nrow(iucn_row) > 0L && "occupied_states" %in% names(iucn_row)) .rm_nz(iucn_row$occupied_states[1L]) else ""

  reg_block <- if (nzchar(st_list)) .rm_wrap_lines(sprintf("Regions: %s", st_list), width = 46L) else "Regions: Pending georeferencing"
  card_txt <- paste(
    .rm_wrap_lines(sprintf("Verdict: %s", verd), width = 46L),
    sprintf("Habitat Archetype: %s", gsub("_", " ", hab_arch)),
    sprintf("Parent sensu stricto: %s (n=%d)", par_sp, length(idx_par)),
    sprintf("Seed Anchors: %d | High-Conf.: %d | Review: %d", length(idx_anc), nrow(q_hi), nrow(q_rev)),
    sprintf("EOO (km2): %s -> %s", ifelse(is.finite(iucn_pre_eoo), sprintf("%.1f", iucn_pre_eoo), "NA"), ifelse(is.finite(iucn_post_eoo), sprintf("%.1f", iucn_post_eoo), "NA")),
    sprintf("AOO 2x2 km (km2): %s -> %s", ifelse(is.finite(iucn_pre_aoo), sprintf("%.1f", iucn_pre_aoo), "NA"), ifelse(is.finite(iucn_post_aoo), sprintf("%.1f", iucn_post_aoo), "NA")),
    sprintf("IUCN Criterion B: %s | NatureServe: %s", iucn_cat, ns_grk),
    reg_block,
    sep = "\n"
  )

  if (nzchar(eco_col)) {
    v_par <- suppressWarnings(as.numeric(master_df[[eco_col]][idx_par]))
    v_tgt <- suppressWarnings(as.numeric(master_df[[eco_col]][c(idx_anc, idx_hi)]))
    df_b <- rbind(
      data.frame(grp = "Parent sensu stricto", val = v_par[is.finite(v_par)], stringsAsFactors = FALSE),
      data.frame(grp = "Delimited Taxon", val = v_tgt[is.finite(v_tgt)], stringsAsFactors = FALSE)
    )
    df_b$grp <- factor(df_b$grp, levels = c("Parent sensu stricto", "Delimited Taxon"))
    p_b <- ggplot2::ggplot(df_b, ggplot2::aes(x = .data$grp, y = .data$val, fill = .data$grp)) +
      ggplot2::geom_boxplot(width = 0.45, alpha = 0.55, outlier.shape = NA, color = "#334155") +
      ggplot2::geom_point(position = ggplot2::position_jitter(width = 0.14, height = 0, seed = 42L), size = 1.9, alpha = 0.72, color = "#1E293B") +
      ggplot2::scale_fill_manual(values = c("Parent sensu stricto" = "#94A3B8", "Delimited Taxon" = "#D55E00"), guide = "none") +
      ggplot2::labs(title = "B. Ecological Contrast & IUCN Summary", subtitle = card_txt, x = NULL, y = gsub("_", " ", eco_col)) +
      theme_plantmatics_pub(base_size = 9.5) +
      ggplot2::theme(plot.subtitle = ggplot2::element_text(family = "mono", size = 8.2, lineheight = 1.25))
  } else {
    p_b <- ggplot2::ggplot() +
      ggplot2::annotate("text", x = 0.05, y = 0.5, label = card_txt, hjust = 0, vjust = 0.5, family = "mono", size = 3.2, color = "#1E293B") +
      ggplot2::xlim(0, 1) + ggplot2::ylim(0, 1) +
      ggplot2::labs(title = "B. Pre/Post-Recruitment IUCN Scorecard") +
      ggplot2::theme_void() + ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 11))
  }

  comb <- if (requireNamespace("patchwork", quietly = TRUE)) {
    p_map + p_b + patchwork::plot_layout(widths = c(1.65, 1.0))
  } else p_map
  save_packera_png_300(comb, out_png, width = 13.5, height = 7.4, dpi = 300L)
  invisible(out_png)
}

render_delimited_range_atlas_png <- function(master_df, concepts_df, queue_df, iucn_df, out_png) {
  if (!requireNamespace("ggplot2", quietly = TRUE) || !exists("save_packera_png_300", mode = "function") || nrow(concepts_df) == 0L) {
    return(invisible(NULL))
  }
  n <- nrow(master_df)
  cat_v <- .rm_nz(master_df$catalogNumber)
  lat_v <- if ("decimalLatitude" %in% names(master_df)) suppressWarnings(as.numeric(master_df$decimalLatitude)) else rep(NA_real_, n)
  lon_v <- if ("decimalLongitude" %in% names(master_df)) suppressWarnings(as.numeric(master_df$decimalLongitude)) else rep(NA_real_, n)
  cent_v <- .rm_bool(master_df, "is_centroid_or_inst_coord", n)
  sens_v <- .rm_bool(master_df, "is_sensitive_locality", n)
  geo_ok <- is.finite(lat_v) & is.finite(lon_v) & abs(lat_v) <= 90.0 & abs(lon_v) <= 180.0 & !(abs(lat_v) < 1e-4 & abs(lon_v) < 1e-4) & !cent_v

  pts_list <- list()
  for (i in seq_len(nrow(concepts_df))) {
    cr <- concepts_df[i, , drop = FALSE]
    cid <- .rm_nz(cr$concept_id[1L])
    lbl <- .rm_nz(cr$formal_or_provisional_name[1L]); if (!nzchar(lbl)) lbl <- .rm_nz(cr$target_taxon_label[1L])
    anc <- .rm_parse_set(cr$anchor_catalog_numbers[1L])
    q_hi <- if (is.data.frame(queue_df) && nrow(queue_df) > 0L) queue_df[queue_df$concept_id == cid & queue_df$annotation_tier == "High_Confidence_Annotation_Reassign", , drop = FALSE] else data.frame()
    hi_c <- if (nrow(q_hi) > 0L) unique(.rm_nz(q_hi$catalogNumber)) else character(0)
    idx_v <- which((cat_v %in% unique(c(anc, hi_c))) & geo_ok)
    if (length(idx_v) == 0L) next
    red_i <- any(sens_v[idx_v])
    if (is.data.frame(iucn_df) && nrow(iucn_df) > 0L && "concept_id" %in% names(iucn_df) && "requires_locality_redaction" %in% names(iucn_df)) {
      ir <- iucn_df[iucn_df$concept_id == cid, , drop = FALSE]
      if (nrow(ir) > 0L) red_i <- red_i || isTRUE(as.logical(ir$requires_locality_redaction[1L]))
    }
    lo <- if (red_i) round(lon_v[idx_v], 1) else lon_v[idx_v]
    la <- if (red_i) round(lat_v[idx_v], 1) else lat_v[idx_v]
    pts_list[[length(pts_list) + 1L]] <- data.frame(
      taxon_label = rep(lbl, length(idx_v)), decimalLongitude = lo, decimalLatitude = la,
      provenance = ifelse(cat_v[idx_v] %in% anc, "Anchor", "High_Conf_Recruit"), stringsAsFactors = FALSE
    )
  }
  if (length(pts_list) == 0L) return(invisible(NULL))
  all_p <- do.call(rbind, pts_list)
  m_ctx <- build_global_projected_basemap_gg(all_p$decimalLongitude, all_p$decimalLatitude)
  proj_p <- project_global_lonlat_points_r(all_p, m_ctx)
  pal_ok <- c("#D55E00", "#0072B2", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#332288", "#882255", "#44AA99", "#AA4499")
  u_tx <- unique(proj_p$taxon_label)
  col_v <- stats::setNames(rep(pal_ok, length.out = length(u_tx)), u_tx)

  p_atl <- m_ctx$plot +
    ggplot2::geom_point(data = proj_p, ggplot2::aes(x = .data$map_x, y = .data$map_y, color = .data$taxon_label, shape = .data$provenance), size = 2.6, alpha = 0.88) +
    ggplot2::scale_color_manual(name = "Delimited / Resurrected Taxon", values = col_v, labels = function(x) vapply(x, .rm_wrap_lines, character(1L), width = 44L)) +
    ggplot2::scale_shape_manual(name = "Provenance", values = c(Anchor = 17L, High_Conf_Recruit = 16L)) +
    ggplot2::guides(
      color = ggplot2::guide_legend(ncol = 2L, byrow = TRUE),
      shape = ggplot2::guide_legend(nrow = 1L)
    ) +
    ggplot2::labs(
      title = "Delimited & Resurrected Taxa Comparative Range Atlas",
      subtitle = .rm_wrap_lines(sprintf("Verified anchors + high-confidence herbarium recruits across %d taxa (%s)", length(u_tx), m_ctx$crs_spec$crs_label), width = 95L),
      x = NULL, y = NULL
    ) +
    theme_plantmatics_pub(base_size = 9.5) +
    ggplot2::theme(legend.position = "bottom", legend.box = "vertical", legend.text = ggplot2::element_text(size = 8.0), strip.text = ggplot2::element_text(size = 8.2))
  if (length(u_tx) > 4L) {
    p_atl <- p_atl + ggplot2::facet_wrap(~ taxon_label, ncol = min(3L, length(u_tx)), labeller = ggplot2::label_wrap_gen(width = 34L))
  }
  n_rows_f <- ceiling(length(u_tx) / 3.0)
  h_atl <- if (length(u_tx) > 4L) min(16.0, 4.0 + 3.2 * n_rows_f) else 8.2
  save_packera_png_300(p_atl, out_png, width = 14.0, height = h_atl, dpi = 300L)
  invisible(out_png)
}

render_all_delimited_range_maps_r <- function(master_df, concepts_df, queue_df, iucn_df, out_figs_dir) {
  dir.create(out_figs_dir, recursive = TRUE, showWarnings = FALSE)
  if (!is.data.frame(concepts_df) || nrow(concepts_df) == 0L) return(character(0))
  render_one <- function(i) {
    cr <- concepts_df[i, , drop = FALSE]
    cid <- .rm_nz(cr$concept_id[1L])
    slug <- .rm_slug(if (nzchar(.rm_nz(cr$target_taxon_label[1L]))) cr$target_taxon_label[1L] else cid)
    out_p <- file.path(out_figs_dir, sprintf("Figure_Range_Map_%s.png", slug))
    q_sub <- if (is.data.frame(queue_df) && nrow(queue_df) > 0L) queue_df[queue_df$concept_id == cid, , drop = FALSE] else data.frame()
    i_row <- if (is.data.frame(iucn_df) && nrow(iucn_df) > 0L && "concept_id" %in% names(iucn_df)) iucn_df[iucn_df$concept_id == cid, , drop = FALSE] else data.frame()
    render_single_delimited_range_plate_png(master_df, cr, q_sub, i_row, out_p)
    out_p
  }
  n_c <- nrow(concepts_df)
  nw <- if (n_c >= 2L && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(8L, n_c) else 1L
  pngs <- if (nw > 1L && exists("plantmatics_par_lapply", mode = "function")) {
    unlist(plantmatics_par_lapply(seq_len(n_c), render_one, mc.cores = nw, mc.preschedule = FALSE), use.names = FALSE)
  } else vapply(seq_len(n_c), render_one, character(1L))
  atlas_p <- file.path(out_figs_dir, "Figure_Delimited_Taxa_Range_Atlas.png")
  render_delimited_range_atlas_png(master_df, concepts_df, queue_df, iucn_df, atlas_p)
  c(pngs, atlas_p)
}

main_delimited_range_maps <- function(args = commandArgs(trailingOnly = TRUE)) {
  get_arg <- function(flag, def = "") {
    idx <- which(args == flag)
    if (length(idx) > 0L && idx[1L] < length(args)) args[idx[1L] + 1L] else def
  }
  sdir <- get_arg("--stage-dir", "")
  if (!nzchar(sdir) || !dir.exists(sdir)) stop("Provide --stage-dir pointing to followup_annotation_and_ranges directory.")
  rc <- function(p) if (file.exists(p) && file.info(p)$size > 4L) utils::read.csv(p, stringsAsFactors = FALSE) else data.frame()
  m_df <- rc(file.path(sdir, "_inputs", "master_for_recruitment.csv"))
  c_df <- rc(file.path(sdir, "_inputs", "delimited_concepts_registry.csv"))
  q_df <- rc(file.path(sdir, "Delimited_Taxa_Annotation_Queue.csv"))
  i_df <- rc(file.path(sdir, "Delimited_Taxa_Range_and_IUCN_Summary.csv"))
  out_figs <- file.path(sdir, "outputs", "figures")
  if (nrow(m_df) > 0L && nrow(c_df) > 0L) {
    render_all_delimited_range_maps_r(m_df, c_df, q_df, i_df, out_figs)
  }
  invisible(TRUE)
}

if (sys.nframe() == 0L) main_delimited_range_maps()
