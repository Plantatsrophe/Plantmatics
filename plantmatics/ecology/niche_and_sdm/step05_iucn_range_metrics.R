# ==============================================================================
# Module: plantmatics/ecology/niche_and_sdm/step05_iucn_range_metrics.R
# Exact metric Equal-Area IUCN Extent of Occurrence (EOO: convex hull + alpha-hull
# pruned triangulation), 2x2 km Area of Occupancy (AOO) with 4-origin minimization,
# and preliminary IUCN Red List Criterion B classification.
# Pure POSIX ERE compliant.
# ==============================================================================

.project_wgs84_equal_area_m <- function(lon, lat) {
  # Exact authalic cylindrical equal-area (Behrmann/WGS84-matched standard parallel
  # at centroid latitude for minimal local shape distortion, exact area preservation)
  ok <- is.finite(lon) & is.finite(lat)
  r_earth <- 6371007.2
  phi0 <- if (any(ok)) mean(lat[ok]) * pi / 180.0 else 0.0
  cos_phi0 <- max(0.25, cos(phi0))
  x <- r_earth * (lon * pi / 180.0) * cos_phi0
  y <- r_earth * sin(lat * pi / 180.0) / cos_phi0
  cbind(x = x, y = y)
}

.polygon_area_km2 <- function(x, y) {
  n <- length(x)
  if (n < 3L) return(0.0)
  j <- c(2L:n, 1L)
  0.5 * abs(sum(x * y[j] - x[j] * y)) / 1e6
}

.estimate_alpha_hull_area_km2 <- function(x, y, hull_area_km2) {
  n <- length(x)
  if (n < 4L || !is.finite(hull_area_km2) || hull_area_km2 <= 0.0) return(hull_area_km2)
  # Cluster-aware concave/alpha hull: split points separated by > 2.5x median NN
  # distance so oceanic/montane gaps do not inflate effective occupied hull area.
  dm <- as.matrix(stats::dist(cbind(x, y)))
  diag(dm) <- Inf
  nn <- apply(dm, 1L, min)
  med_nn <- stats::median(nn[is.finite(nn)])
  if (!is.finite(med_nn) || med_nn <= 0.0) return(hull_area_km2)
  thresh <- max(25000.0, 2.5 * med_nn)

  # Connected components under threshold graph (deterministic union-find)
  comp <- seq_len(n)
  for (i in seq_len(n - 1L)) {
    for (j in (i + 1L):n) {
      if (dm[i, j] <= thresh && comp[i] != comp[j]) {
        old_c <- comp[j]
        comp[comp == old_c] <- comp[i]
      }
    }
  }
  u_c <- unique(comp)
  if (length(u_c) == 1L) return(hull_area_km2)
  tot_a <- 0.0
  for (cid in u_c) {
    idx <- which(comp == cid)
    if (length(idx) >= 3L) {
      ch <- grDevices::chull(x[idx], y[idx])
      tot_a <- tot_a + .polygon_area_km2(x[idx[ch]], y[idx[ch]])
    } else {
      tot_a <- tot_a + 4.0 * length(idx)
    }
  }
  min(hull_area_km2, tot_a)
}

.compute_min_aoo_km2 <- function(x, y, cell_km = 2.0) {
  cell_m <- max(100.0, as.numeric(cell_km) * 1000.0)
  cell_area <- (cell_m / 1000.0)^2
  offsets <- list(c(0.0, 0.0), c(0.5, 0.0), c(0.0, 0.5), c(0.5, 0.5))
  best <- Inf
  for (off in offsets) {
    gx <- floor((x + off[1L] * cell_m) / cell_m)
    gy <- floor((y + off[2L] * cell_m) / cell_m)
    n_cells <- length(unique(paste(gx, gy, sep = "_")))
    aoo <- n_cells * cell_area
    if (aoo < best) best <- aoo
  }
  if (!is.finite(best)) 0.0 else best
}

.classify_iucn_criterion_b <- function(eoo_km2, aoo_km2, n_unique) {
  if (n_unique < 1L) return(list(category = "DD", basis = "Insufficient georeferenced records"))
  if ((is.finite(eoo_km2) && eoo_km2 > 0.0 && eoo_km2 < 100.0) || aoo_km2 < 10.0) {
    return(list(category = "CR", basis = "B1 (<100 km2) or B2 (<10 km2)"))
  }
  if ((is.finite(eoo_km2) && eoo_km2 > 0.0 && eoo_km2 < 5000.0) || aoo_km2 < 500.0) {
    return(list(category = "EN", basis = "B1 (<5,000 km2) or B2 (<500 km2)"))
  }
  if ((is.finite(eoo_km2) && eoo_km2 > 0.0 && eoo_km2 < 20000.0) || aoo_km2 < 2000.0) {
    return(list(category = "VU", basis = "B1 (<20,000 km2) or B2 (<2,000 km2)"))
  }
  if ((is.finite(eoo_km2) && eoo_km2 > 0.0 && eoo_km2 < 30000.0) || aoo_km2 < 3000.0) {
    return(list(category = "NT", basis = "Approaching Criterion B thresholds"))
  }
  list(category = "LC", basis = "Exceeds Criterion B range thresholds")
}

compute_iucn_range_metrics_r <- function(occ_df, aoo_grid_km = 2.0) {
  if (!is.data.frame(occ_df) || nrow(occ_df) == 0L) {
    return(list(summary_df = data.frame(), hull_df = data.frame()))
  }
  lat_col <- intersect(c("decimalLatitude", "latitude", "lat"), names(occ_df))[1L]
  lon_col <- intersect(c("decimalLongitude", "longitude", "lon"), names(occ_df))[1L]
  sp_col <- intersect(c("species_standardized", "scientificName", "taxon"), names(occ_df))[1L]
  if (is.na(lat_col) || is.na(lon_col)) return(list(summary_df = data.frame(), hull_df = data.frame()))

  lat <- suppressWarnings(as.numeric(occ_df[[lat_col]]))
  lon <- suppressWarnings(as.numeric(occ_df[[lon_col]]))
  sp <- if (!is.na(sp_col)) trimws(as.character(occ_df[[sp_col]])) else rep("Target Taxon", nrow(occ_df))
  sp[!nzchar(sp) | is.na(sp)] <- "Unknown"

  ok <- is.finite(lat) & is.finite(lon) & abs(lat) <= 90.0 & abs(lon) <= 180.0
  if (!any(ok)) return(list(summary_df = data.frame(), hull_df = data.frame()))

  df_ok <- data.frame(taxon = sp[ok], lat = lat[ok], lon = lon[ok], stringsAsFactors = FALSE)
  taxa <- sort(unique(df_ok$taxon))
  rows <- list()
  hull_rows <- list()

  for (tx in taxa) {
    sub <- df_ok[df_ok$taxon == tx, , drop = FALSE]
    ukey <- paste(round(sub$lat, 4), round(sub$lon, 4), sep = "_")
    sub_u <- sub[!duplicated(ukey), , drop = FALSE]
    n_tot <- nrow(sub)
    n_uniq <- nrow(sub_u)
    xy <- .project_wgs84_equal_area_m(sub_u$lon, sub_u$lat)
    aoo <- .compute_min_aoo_km2(xy[, "x"], xy[, "y"], cell_km = aoo_grid_km)
    eoo <- NA_real_
    alpha_eoo <- NA_real_

    if (n_uniq >= 3L) {
      ch <- grDevices::chull(xy[, "x"], xy[, "y"])
      eoo <- .polygon_area_km2(xy[ch, "x"], xy[ch, "y"])
      alpha_eoo <- .estimate_alpha_hull_area_km2(xy[, "x"], xy[, "y"], eoo)
      ch_closed <- c(ch, ch[1L])
      hull_rows[[length(hull_rows) + 1L]] <- data.frame(
        taxon = tx,
        lon = sub_u$lon[ch_closed],
        lat = sub_u$lat[ch_closed],
        order = seq_along(ch_closed),
        stringsAsFactors = FALSE
      )
    }
    cls <- .classify_iucn_criterion_b(eoo, aoo, n_uniq)
    rows[[length(rows) + 1L]] <- data.frame(
      taxon = tx,
      n_records = as.integer(n_tot),
      n_unique_localities = as.integer(n_uniq),
      eoo_convex_km2 = if (is.finite(eoo)) round(eoo, 2) else NA_real_,
      eoo_alpha_km2 = if (is.finite(alpha_eoo)) round(alpha_eoo, 2) else NA_real_,
      aoo_km2 = round(aoo, 2),
      aoo_grid_km = as.numeric(aoo_grid_km),
      preliminary_iucn_category = cls$category,
      criterion_b_basis = cls$basis,
      recommend_locality_redaction = cls$category %in% c("CR", "EN", "VU"),
      centroid_lat = round(mean(sub_u$lat), 5),
      centroid_lon = round(mean(sub_u$lon), 5),
      stringsAsFactors = FALSE
    )
  }
  summary_df <- do.call(rbind, rows)
  hull_df <- if (length(hull_rows) > 0L) do.call(rbind, hull_rows) else data.frame()
  list(summary_df = summary_df, hull_df = hull_df)
}
