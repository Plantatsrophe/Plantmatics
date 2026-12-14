if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/synthesis/discovery/step07_habitat_archetype_utils.R
# 100% GIS-Only Habitat Archetype Classifier & Block-Separated Microhabitat
# Gates for Fragmented Outcrop Archipelagos, Riparian Corridors, & Seep/Fens.
# Zero reliance on historical specimen label text (`locality`/`habitat`).
# Pure POSIX ERE compliant (zero Perl escapes).
# ==============================================================================

.ARCH_LITHIC_COLS <- c(
  "fine_soil_ph", "fine_bedrock_depth_cm", "min_bedrock_depth_buffer_cm",
  "dtb_abs_cm_250m", "solus_lithicdpt_q05_cm", "r_horizon_prob_250m",
  "ssurgo_rock_outcrop_pct", "ssurgo_lithic_series_pct", "ssurgo_disk_outcrop_prob",
  "ssurgo_disk_lithic_prob", "fine_rock_outcrop_prob", "outcrop_ler_10km",
  "lithic_outcrop_index", "log_dtb_abs_cm",
  "soil_ca_mg_molar_ratio", "soil_ultramafic_ni_cr_index", "soil_carbonate_c_pct"
)

.ARCH_HYDRO_COLS <- c(
  "log1p_nwi_wetland_dist_m", "ssurgo_disk_hydric_prob",
  "topo_twi_30m", "topo_tpi_30m", "topo_tpi_100m", "topo_tpi_1000m"
)

.ARCH_CLIM_COLS <- c(
  "bio1_temp_mean", "bio4_temp_seasonality", "bio12_precip_annual",
  "bio15_precip_seasonality", "elevation_m"
)

.arch_nz <- function(x) {
  s <- trimws(as.character(x))
  s[is.na(s) | toupper(s) %in% c("NA", "NAN", "NONE", "NULL")] <- ""
  s
}

.arch_bool <- function(df, col, n) {
  if (!(col %in% names(df))) return(rep(FALSE, n))
  v <- df[[col]]
  if (is.logical(v)) return(!is.na(v) & v)
  if (is.numeric(v)) return(is.finite(v) & v != 0)
  tolower(.arch_nz(v)) %in% c("1", "true", "t", "yes", "y")
}

.arch_num <- function(df, cols, n) {
  for (cl in cols) if (cl %in% names(df)) return(suppressWarnings(as.numeric(df[[cl]])))
  rep(NA_real_, n)
}

.arch_chr <- function(df, cols, n) {
  for (cl in cols) {
    if (cl %in% names(df)) {
      v <- .arch_nz(df[[cl]])
      if (any(nzchar(v))) return(v)
    }
  }
  rep("", n)
}

extract_epa_l3_province_r <- function(df, l4_norm_vec) {
  n <- nrow(df)
  l3_raw <- .arch_chr(df, c("epa_l3_code", "ecoregion_l3"), n)
  l3_from_col <- tolower(gsub("[^a-z0-9]+", "", l3_raw))
  l3_from_col[l3_from_col %in% c("", "na", "none", "unknown", "unassigned")] <- ""
  l3_from_l4 <- ifelse(
    grepl("^[0-9]+", l4_norm_vec),
    sub("^([0-9]+).*$", "\\1", l4_norm_vec),
    ""
  )
  ifelse(nzchar(l3_from_col), l3_from_col, l3_from_l4)
}

compute_gis_point_microhabitat_flags_r <- function(df, lith_v) {
  n <- nrow(df)
  nwi_sys <- tolower(.arch_chr(df, c("nwi_wetland_system"), n))
  nwi_dist <- .arch_num(df, c("nwi_wetland_dist_m"), n)
  is_nwi_w <- .arch_bool(df, "is_nwi_wetland", n)
  hydric_p <- .arch_num(df, c("ssurgo_disk_hydric_prob"), n)
  twi30 <- .arch_num(df, c("topo_twi_30m"), n)
  tpi30 <- .arch_num(df, c("topo_tpi_30m"), n)
  tpi100 <- .arch_num(df, c("topo_tpi_100m"), n)
  tpi1000 <- .arch_num(df, c("topo_tpi_1000m"), n)
  surf_cls <- tolower(.arch_chr(df, c("surficial_material_class"), n))

  is_alluv_surf <- grepl("alluv|fluv|floodplain|river|stream|delta", surf_cls)
  is_nwi_riverine <- grepl("^(riverine|r[0-9])", nwi_sys)
  is_nwi_palustrine <- grepl("^(palustrine|p[a-z]{2})", nwi_sys)
  is_incised_valley <- (is.finite(tpi100) & tpi100 <= -1.5) |
    (is.finite(tpi1000) & tpi1000 <= -3.0) |
    (is.finite(tpi30) & tpi30 <= -1.0)
  is_dry_ridge <- (is.finite(tpi100) & tpi100 >= 5.0) |
    (is.finite(tpi30) & tpi30 >= 3.0)
  twi_med <- if (any(is.finite(twi30))) stats::median(twi30[is.finite(twi30)]) else NA_real_
  is_high_twi <- is.finite(twi30) & is.finite(twi_med) & (twi30 >= twi_med)
  is_nwi_upl <- (nwi_sys %in% c("upl", "upland")) | (!is_nwi_w & !nzchar(nwi_sys) & is.finite(nwi_dist) & nwi_dist >= 249.5)
  near_nwi_rip <- !is_nwi_upl & is.finite(nwi_dist) & (nwi_dist <= 200.0)

  is_rip_pt <- !is_dry_ridge & (
    (is_nwi_riverine & (!is.finite(nwi_dist) | nwi_dist <= 350.0)) |
    ((is_nwi_w | is_nwi_palustrine | near_nwi_rip) & (is_incised_valley | is_alluv_surf)) |
    (is_alluv_surf & (is_incised_valley | is_high_twi | (is.finite(hydric_p) & hydric_p >= 0.15))) |
    (is_incised_valley & (is_high_twi | (is.finite(hydric_p) & hydric_p >= 0.15)) & (!is.finite(nwi_dist) | near_nwi_rip))
  )

  is_ro <- .arch_bool(df, "is_rock_outcrop", n)
  is_az <- .arch_bool(df, "is_azonal_lithology", n)
  is_az_buf <- .arch_bool(df, "azonal_lithology_presence_buffer", n)
  ro_pct <- .arch_num(df, c("ssurgo_rock_outcrop_pct"), n)
  ro_prob <- .arch_num(df, c("ssurgo_disk_outcrop_prob", "fine_rock_outcrop_prob"), n)
  lith_prob <- .arch_num(df, c("ssurgo_disk_lithic_prob", "ssurgo_lithic_series_pct"), n)
  if (any(is.finite(lith_prob) & lith_prob > 1.5)) lith_prob <- lith_prob / 100.0
  dtb250 <- .arch_num(df, c("dtb_abs_cm_250m", "fine_bedrock_depth_cm"), n)
  solus_q05 <- .arch_num(df, c("solus_lithicdpt_q05_cm", "min_bedrock_depth_buffer_cm"), n)
  r_prob <- .arch_num(df, c("r_horizon_prob_250m"), n)
  if (any(is.finite(r_prob) & r_prob > 1.5)) r_prob <- r_prob / 100.0
  ni_cr <- .arch_num(df, c("soil_ultramafic_ni_cr_index"), n)
  ca_mg <- .arch_num(df, c("soil_ca_mg_molar_ratio"), n)

  has_fine_rock_raster <- is.finite(ro_prob) | is.finite(ro_pct) | is.finite(lith_prob) |
    is.finite(dtb250) | is.finite(solus_q05) | is.finite(r_prob)
  has_fine_rock_hit <- is_ro |
    (is.finite(ro_pct) & ro_pct >= 5.0) |
    (is.finite(ro_prob) & ro_prob >= 0.08) |
    (is.finite(lith_prob) & lith_prob >= 0.25) |
    (is.finite(dtb250) & dtb250 <= 60.0) |
    (is.finite(solus_q05) & solus_q05 <= 50.0) |
    (is.finite(r_prob) & r_prob >= 0.45)
  is_outcrop_pt <- ifelse(has_fine_rock_raster, has_fine_rock_hit, is_ro | is_az | is_az_buf)

  is_fen_lith <- grepl("fen|seep|bog|wet|marsh|swamp|peat|muck", lith_v)
  is_fen_pt <- !is_rip_pt & !is_dry_ridge & (
    is_fen_lith |
    is_nwi_palustrine |
    (is_nwi_w & (!is.finite(nwi_dist) | nwi_dist <= 200.0)) |
    (!is_nwi_upl & is.finite(nwi_dist) & nwi_dist <= 150.0) |
    (is.finite(hydric_p) & hydric_p >= 0.25)
  )

  list(
    is_rip_pt = is_rip_pt,
    is_outcrop_pt = is_outcrop_pt,
    is_fen_pt = is_fen_pt,
    is_dry_ridge = is_dry_ridge,
    is_az_buf = is_az_buf,
    is_nwi_upl = is_nwi_upl,
    has_fine_rock_raster = has_fine_rock_raster,
    is_ultramafic_pt = grepl("ultramafic|serpentin|peridotit|dunite", lith_v) | (is.finite(ni_cr) & (ni_cr >= 5.3) & (!is.finite(ca_mg) | ca_mg <= 0.85)),
    nwi_dist = nwi_dist,
    tpi100 = tpi100
  )
}

infer_gis_habitat_archetype_r <- function(df, anchor_idx, geo_ok, flags) {
  anc_use <- anchor_idx[geo_ok[anchor_idx]]
  if (length(anc_use) == 0L) anc_use <- anchor_idx
  if (length(anc_use) == 0L) return("Zonal_Matrix_Continuum")

  is_ultra_anc <- mean(flags$is_ultramafic_pt[anc_use]) >= 0.50
  rip_frac <- mean(flags$is_rip_pt[anc_use])
  fen_frac <- mean(flags$is_fen_pt[anc_use])
  out_frac <- mean(flags$is_outcrop_pt[anc_use])

  if (rip_frac >= 0.50 && !is_ultra_anc) return("Riparian_Hydro_Corridor")
  if (fen_frac >= 0.50) return("Azonal_Wetland_Seep_Fen")
  if (out_frac >= 0.50) return("Azonal_Outcrop_Archipelago")
  "Zonal_Matrix_Continuum"
}

compute_gis_subaxis_gates_r <- function(
  df, anchor_idx, cand_idx, archetype, flags, lith_ok, in_anc_cty, in_anc_l4, in_anc_l3, env_z_fn
) {
  n <- nrow(df)
  nc <- length(cand_idx)
  work_df <- df
  if ("nwi_wetland_dist_m" %in% names(work_df)) {
    nd <- suppressWarnings(as.numeric(work_df$nwi_wetland_dist_m))
    work_df$log1p_nwi_wetland_dist_m <- ifelse(is.finite(nd), log1p(pmax(0.0, nd) / 25.0), NA_real_)
  }

  lithic_z <- env_z_fn(work_df, anchor_idx, cand_idx, .ARCH_LITHIC_COLS)
  hydro_z <- env_z_fn(work_df, anchor_idx, cand_idx, .ARCH_HYDRO_COLS)
  clim_z <- env_z_fn(work_df, anchor_idx, cand_idx, .ARCH_CLIM_COLS)

  has_lithic <- is.finite(lithic_z)
  has_hydro <- is.finite(hydro_z)
  has_cl <- is.finite(clim_z)

  if (archetype == "Azonal_Outcrop_Archipelago") {
    micro_ok <- flags$is_outcrop_pt[cand_idx]
    strict_ok <- micro_ok & lith_ok & (!has_lithic | lithic_z <= 2.0) & (!has_cl | clim_z <= 2.0) & (has_lithic | has_cl | in_anc_cty)
    env_ok <- micro_ok & lith_ok & (!has_lithic | lithic_z <= 2.25) & (!has_cl | clim_z <= 2.25) & (has_lithic | has_cl | in_anc_l4 | in_anc_l3)
    disj_ok <- micro_ok & lith_ok & (!has_lithic | lithic_z <= 2.25) & (has_cl & clim_z <= 2.25)
    primary_ed_z <- lithic_z
  } else if (archetype == "Riparian_Hydro_Corridor") {
    anc_tpi <- flags$tpi100[anchor_idx]
    anc_tpi_fin <- anc_tpi[is.finite(anc_tpi)]
    tpi_cap <- if (length(anc_tpi_fin) >= 1L) max(2.0, as.numeric(stats::quantile(anc_tpi_fin, probs = 0.90, names = FALSE)) + 2.5) else 2.5
    c_tpi <- flags$tpi100[cand_idx]
    c_nd <- flags$nwi_dist[cand_idx]
    non_ridge_ok <- !flags$is_dry_ridge[cand_idx] & (!is.finite(c_tpi) | c_tpi <= tpi_cap)
    micro_ok <- non_ridge_ok & (flags$is_rip_pt[cand_idx] | (!flags$is_nwi_upl[cand_idx] & is.finite(c_nd) & c_nd <= 200.0))
    strict_ok <- micro_ok & (!has_hydro | hydro_z <= 2.0) & (!has_cl | clim_z <= 2.0) & (has_hydro | has_cl | in_anc_cty)
    env_ok <- micro_ok & (!has_hydro | hydro_z <= 2.25) & (!has_cl | clim_z <= 2.25) & (has_hydro | has_cl | in_anc_l4 | in_anc_l3)
    disj_ok <- micro_ok & (!has_hydro | hydro_z <= 2.25) & (has_cl & clim_z <= 2.25)
    primary_ed_z <- hydro_z
  } else if (archetype == "Azonal_Wetland_Seep_Fen") {
    micro_ok <- flags$is_fen_pt[cand_idx] & !flags$is_dry_ridge[cand_idx]
    strict_ok <- micro_ok & lith_ok & (!has_hydro | hydro_z <= 2.0) & (!has_lithic | lithic_z <= 2.0) & (!has_cl | clim_z <= 2.0) & (has_hydro | has_lithic | has_cl | in_anc_cty)
    env_ok <- micro_ok & lith_ok & (!has_hydro | hydro_z <= 2.25) & (!has_lithic | lithic_z <= 2.25) & (!has_cl | clim_z <= 2.25) & (has_hydro | has_lithic | has_cl | in_anc_l4 | in_anc_l3)
    disj_ok <- micro_ok & lith_ok & (!has_hydro | hydro_z <= 2.25) & (!has_lithic | lithic_z <= 2.25) & (has_cl & clim_z <= 2.25)
    primary_ed_z <- ifelse(has_hydro & has_lithic, pmax(hydro_z, lithic_z), ifelse(has_hydro, hydro_z, lithic_z))
  } else {
    all_ed_z <- env_z_fn(work_df, anchor_idx, cand_idx, unique(c(.ARCH_LITHIC_COLS, "fine_soil_sand", "fine_soil_clay", "topo_tri_500m")))
    has_ed <- is.finite(all_ed_z)
    micro_ok <- rep(TRUE, nc)
    strict_ok <- ((!has_ed | all_ed_z <= 2.0) & (!has_cl | clim_z <= 2.0) & lith_ok) & (has_ed | has_cl | in_anc_cty)
    env_ok <- ((!has_ed | all_ed_z <= 2.25) & (!has_cl | clim_z <= 2.25) & lith_ok) & (has_ed | has_cl | in_anc_l4)
    disj_ok <- (has_ed & all_ed_z <= 2.25) & (has_cl & clim_z <= 2.25) & lith_ok
    primary_ed_z <- all_ed_z
  }

  list(
    microhabitat_ok = micro_ok,
    lithic_z = lithic_z,
    hydro_z = hydro_z,
    edaphic_z = primary_ed_z,
    clim_z = clim_z,
    eco_strict_ok = strict_ok,
    eco_envelope_ok = env_ok,
    eco_disj_ok = disj_ok
  )
}
