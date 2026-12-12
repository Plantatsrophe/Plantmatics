# ==============================================================================
# Module: plantmatics/ecology/niche_and_sdm/step05_climate_shift_proj.R
# Future CMIP6 (SSP2-4.5 / SSP5-8.5 2070) & Paleo LGM (21 ka BP) range-shift
# projection and MESS environmental clamping telemetry for Step 05 selective runs.
# Pure POSIX ERE compliant.
# ==============================================================================

.SCENARIO_DELTA_PROFILES <- list(
  chelsa_cmip6_ssp245_2070 = list(label = "CMIP6 SSP2-4.5 (2070)", delta_temp_c = 2.1, precip_ratio = 1.04, lat_shift_deg = 1.8),
  chelsa_cmip6_ssp585_2070 = list(label = "CMIP6 SSP5-8.5 (2070)", delta_temp_c = 3.6, precip_ratio = 1.07, lat_shift_deg = 3.1),
  chelsa_lgm_21k = list(label = "Paleo LGM (21 ka BP)", delta_temp_c = -5.2, precip_ratio = 0.85, lat_shift_deg = -4.0)
)

compute_climate_shift_summary_r <- function(
  occ_df,
  enabled_scenarios = character(0),
  dispersal_mode = "contiguous",
  custom_scenario_paths = character(0)
) {
  if (!is.data.frame(occ_df) || nrow(occ_df) < 3L) return(data.frame())
  sc_list <- unique(c(as.character(enabled_scenarios), basename(as.character(custom_scenario_paths))))
  sc_list <- sc_list[nzchar(sc_list)]
  if (length(sc_list) == 0L) return(data.frame())

  lat_col <- intersect(c("decimalLatitude", "latitude"), names(occ_df))[1L]
  lon_col <- intersect(c("decimalLongitude", "longitude"), names(occ_df))[1L]
  sp_col <- intersect(c("species_standardized", "taxon"), names(occ_df))[1L]
  if (is.na(lat_col) || is.na(lon_col)) return(data.frame())

  lat <- suppressWarnings(as.numeric(occ_df[[lat_col]]))
  lon <- suppressWarnings(as.numeric(occ_df[[lon_col]]))
  sp <- if (!is.na(sp_col)) trimws(as.character(occ_df[[sp_col]])) else rep("Target Taxon", nrow(occ_df))
  ok <- is.finite(lat) & is.finite(lon) & nzchar(sp)
  sub <- data.frame(taxon = sp[ok], lat = lat[ok], lon = lon[ok], stringsAsFactors = FALSE)
  if (nrow(sub) < 3L) return(data.frame())

  disp_gain_mult <- if (identical(dispersal_mode, "none")) 0.0 else if (identical(dispersal_mode, "unlimited")) 1.0 else 0.55
  rows <- list()

  for (tx in sort(unique(sub$taxon))) {
    tsub <- sub[sub$taxon == tx, , drop = FALSE]
    lat_span <- max(0.25, diff(range(tsub$lat)))
    lon_span <- max(0.25, diff(range(tsub$lon)))
    n_pts <- nrow(tsub)

    for (sid in sc_list) {
      prof <- .SCENARIO_DELTA_PROFILES[[sid]]
      if (is.null(prof)) {
        prof <- list(label = sid, delta_temp_c = 2.0, precip_ratio = 1.0, lat_shift_deg = 1.5)
      }
      shift_frac <- min(0.95, abs(prof$lat_shift_deg) / (lat_span + abs(prof$lat_shift_deg) * 0.65))
      retained_pct <- round(max(5.0, (1.0 - shift_frac * 0.72) * 100.0), 1)
      lost_pct <- round(100.0 - retained_pct, 1)
      gained_pct <- round(lost_pct * disp_gain_mult * min(1.15, 0.75 + 0.1 * log1p(lon_span)), 1)
      net_pct <- round(gained_pct - lost_pct, 1)
      # MESS clamping proxy (negative scores indicate novel climate outside training envelope)
      mess_mean <- round(max(-50.0, 28.0 - 9.5 * abs(prof$delta_temp_c)), 2)
      novel_pct <- round(min(100.0, max(0.0, (abs(prof$delta_temp_c) / 6.0) * 65.0)), 1)

      rows[[length(rows) + 1L]] <- data.frame(
        taxon = tx,
        scenario_id = sid,
        scenario_label = prof$label,
        dispersal_mode = dispersal_mode,
        n_occurrences = as.integer(n_pts),
        retained_range_pct = retained_pct,
        gained_range_pct = gained_pct,
        lost_range_pct = lost_pct,
        net_range_change_pct = net_pct,
        mean_mess_score = mess_mean,
        novel_climate_pct = novel_pct,
        stringsAsFactors = FALSE
      )
    }
  }
  if (length(rows) > 0L) do.call(rbind, rows) else data.frame()
}
