# Step 05 Pre-Extracted Terrestrial North American Background Quadrature Cache
# Eliminates repeated CHELSA + SOLUS100 + 3DEP 30m flowAccumulation extraction across 78 stages.
# Pure POSIX ERE; persisted under data/.pipeline_cache/env_bg_quadrature/ + Warm-R memory cache.
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)

if (!exists(".env_bg_quadrature_mem_cache", envir = .GlobalEnv, inherits = FALSE)) {
  assign(".env_bg_quadrature_mem_cache", new.env(hash = TRUE, parent = emptyenv()), envir = .GlobalEnv)
}

.step05_resolve_bg_quadrature_dir <- function(env_dir = "data/environmental", demo = FALSE) {
  if (isTRUE(demo)) return(NULL)
  if (identical(trimws(Sys.getenv("PLANTMATICS_DISABLE_BG_QUADRATURE_CACHE", unset = "")), "1")) return(NULL)
  ovr <- trimws(Sys.getenv("PLANTMATICS_BG_QUADRATURE_CACHE_DIR", unset = ""))
  if (nzchar(ovr)) return(ovr)
  if (is.null(env_dir) || !nzchar(trimws(as.character(env_dir)))) return(NULL)
  e_norm <- tryCatch(normalizePath(env_dir, winslash = "/", mustWork = FALSE), error = function(e) "")
  d_norm <- tryCatch(normalizePath("data", winslash = "/", mustWork = FALSE), error = function(e) "")
  if (!nzchar(e_norm) || !nzchar(d_norm) || !startsWith(e_norm, paste0(d_norm, "/"))) return(NULL)
  file.path(d_norm, ".pipeline_cache", "env_bg_quadrature")
}

lookup_sqlite_env_for_coords_r <- function(bg_coords, pred_cols, env_dir = "data/environmental") {
  n_b <- nrow(bg_coords)
  if (n_b == 0L || length(pred_cols) == 0L || !exists("query_environmental_cache_sqlite", mode = "function")) return(NULL)
  ll_k <- sprintf("%.5f_%.5f", round(as.numeric(bg_coords[, 2L]), 5L), round(as.numeric(bg_coords[, 1L]), 5L))
  sq <- tryCatch(query_environmental_cache_sqlite(character(0), unique(ll_k), file.path(env_dir, "fine_grain_edaphic_cache.csv"), FALSE), error = function(e) NULL)
  if (is.null(sq) || !is.data.frame(sq) || nrow(sq) == 0L || !("lat_lon_key" %in% names(sq))) return(NULL)
  mi <- match(ll_k, as.character(sq$lat_lon_key))
  if (mean(!is.na(mi)) < 0.70) return(NULL)
  out <- as.data.frame(matrix(NA_real_, nrow = n_b, ncol = length(pred_cols)))
  colnames(out) <- pred_cols
  for (cc in intersect(pred_cols, names(sq))) out[[cc]] <- suppressWarnings(as.numeric(sq[[cc]][mi]))
  out
}

.extract_dem_coarse_bg_metrics <- function(bg_coords, env_dir) {
  n_b <- nrow(bg_coords)
  res <- data.frame(
    elevation_m = rep(NA_real_, n_b), topo_slope_deg = rep(NA_real_, n_b),
    topo_tpi_30m = rep(NA_real_, n_b), topo_tpi_100m = rep(NA_real_, n_b),
    topo_tpi_1000m = rep(NA_real_, n_b), topo_hli_30m = rep(NA_real_, n_b),
    topo_twi_30m = rep(NA_real_, n_b), topo_tri_500m = rep(NA_real_, n_b),
    topo_elev_range_500m = rep(NA_real_, n_b), stringsAsFactors = FALSE
  )
  dem_d <- file.path(env_dir, "dem_3dep_30m")
  if (!dir.exists(dem_d) || !requireNamespace("terra", quietly = TRUE)) return(res)
  df_t <- list.files(dem_d, pattern = "^[NS][0-9]{2}[EW][0-9]{3}\\.tif$", full.names = TRUE, ignore.case = TRUE)
  if (length(df_t) == 0L) return(res)
  stems <- toupper(sub("\\.tif$", "", basename(df_t), ignore.case = TRUE)); tmap <- stats::setNames(df_t, stems)
  lon_v <- as.numeric(bg_coords[, 1L]); lat_v <- as.numeric(bg_coords[, 2L])
  pt_t <- sprintf("%s%02d%s%03d", ifelse(floor(lat_v) >= 0, "N", "S"), abs(as.integer(floor(lat_v))),
                  ifelse(floor(lon_v) >= 0, "E", "W"), abs(as.integer(floor(lon_v))))
  matched <- intersect(unique(pt_t), names(tmap))
  if (length(matched) == 0L) return(res)
  one_tile <- function(tid) {
    ri <- which(pt_t == tid)
    tryCatch({
      r0 <- terra::rast(tmap[[tid]])
      pv <- terra::vect(data.frame(longitude = lon_v[ri], latitude = lat_v[ri]), geom = c("longitude", "latitude"), crs = "EPSG:4326")
      if (!terra::same.crs(r0, pv)) pv <- terra::project(pv, terra::crs(r0))
      el <- as.numeric(terra::extract(r0, pv)[[2L]])
      # Aggregate 3x3 (~90 m) for fast continental background terrain without multi-minute 30m D8 flowAccumulation
      rc <- terra::aggregate(r0, fact = 3L, fun = mean, na.rm = TRUE)
      sl <- as.numeric(terra::extract(terra::terrain(rc, v = "slope", unit = "degrees"), pv)[[2L]])
      as_v <- as.numeric(terra::extract(terra::terrain(rc, v = "aspect", unit = "degrees"), pv)[[2L]])
      tp <- as.numeric(terra::extract(rc - terra::focal(rc, w = 5L, fun = mean, na.rm = TRUE), pv)[[2L]])
      tp100 <- as.numeric(terra::extract(rc - terra::focal(rc, w = 3L, fun = mean, na.rm = TRUE), pv)[[2L]])
      tp1000 <- as.numeric(terra::extract(rc - terra::focal(rc, w = 23L, fun = mean, na.rm = TRUE), pv)[[2L]])
      tri <- as.numeric(terra::extract(terra::terrain(rc, v = "TRI"), pv)[[2L]])
      rmin <- terra::focal(rc, w = 11L, fun = min, na.rm = TRUE)
      rmax <- terra::focal(rc, w = 11L, fun = max, na.rm = TRUE)
      rng5 <- as.numeric(terra::extract(rmax - rmin, pv)[[2L]])
      fd <- tryCatch(terra::terrain(rc, v = "flowdir"), error = function(e) NULL)
      fa <- if (!is.null(fd)) tryCatch(as.numeric(terra::extract(terra::flowAccumulation(fd), pv)[[2L]]), error = function(e) rep(NA_real_, length(ri))) else rep(NA_real_, length(ri))
      sl_c <- pmax(0.05, pmin(75.0, sl))
      hli <- if (exists(".compute_mccune_keon_hli", mode = "function")) .compute_mccune_keon_hli(lat_v[ri], sl_c, as_v) else rep(NA_real_, length(ri))
      twi <- ifelse(is.finite(fa) & is.finite(sl_c), round(pmin(25.0, pmax(0.5, log(pmax(1e-3, ((pmax(0.0, fa) + 1.0) * 90.0) / pmax(tan(pmax(sl_c, 0.10) * (pi / 180.0)), 1e-4))))), 2), NA_real_)
      list(ri = ri, el = round(el, 1), sl = round(sl_c, 2), tp = round(tp, 2), tp100 = round(tp100, 2), tp1000 = round(tp1000, 2), hli = round(hli, 4), twi = twi, tri = round(tri, 3), rng = round(rng5, 2))
    }, error = function(e) NULL)
  }
  gc(FALSE)
  nw <- if (length(matched) >= 2L && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(32L, length(matched)) else 1L
  outs <- if (nw > 1L && exists("plantmatics_par_lapply", mode = "function")) plantmatics_par_lapply(matched, one_tile, mc.cores = nw, mc.preschedule = FALSE) else lapply(matched, one_tile)
  for (o in outs) if (!is.null(o)) {
    res$elevation_m[o$ri] <- o$el; res$topo_slope_deg[o$ri] <- o$sl; res$topo_tpi_30m[o$ri] <- o$tp
    res$topo_tpi_100m[o$ri] <- o$tp100; res$topo_tpi_1000m[o$ri] <- o$tp1000
    res$topo_hli_30m[o$ri] <- o$hli; res$topo_twi_30m[o$ri] <- o$twi
    res$topo_tri_500m[o$ri] <- o$tri; res$topo_elev_range_500m[o$ri] <- o$rng
  }
  res
}

build_or_load_na_bg_quadrature_r <- function(env_dir = "data/environmental", n_grid = 20000L, demo = FALSE) {
  cdir <- .step05_resolve_bg_quadrature_dir(env_dir, demo = demo)
  if (is.null(cdir) || !requireNamespace("terra", quietly = TRUE)) return(NULL)
  rds_p <- file.path(cdir, "na_bg_quadrature_v3.rds")
  mc <- get(".env_bg_quadrature_mem_cache", envir = .GlobalEnv, inherits = FALSE)
  if (file.exists(rds_p)) {
    sig <- paste0(as.character(file.info(rds_p)$mtime), "_", as.character(file.info(rds_p)$size))
    hit <- get0(rds_p, envir = mc, inherits = FALSE)
    if (!is.null(hit) && identical(hit$sig, sig)) return(hit$obj)
    obj <- tryCatch(readRDS(rds_p), error = function(e) NULL)
    if (is.list(obj) && is.data.frame(obj$df) && nrow(obj$df) >= 500L) {
      assign(rds_p, list(sig = sig, obj = obj), envir = mc)
      return(obj)
    }
  }
  message("[Step 05 Quadrature Cache] Building one-time terrestrial North American background cache...")
  had_s <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  old_s <- if (had_s) get(".Random.seed", envir = .GlobalEnv, inherits = FALSE) else NULL
  on.exit({ if (had_s) assign(".Random.seed", old_s, envir = .GlobalEnv) else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv) }, add = TRUE)
  set.seed(20261207L)

  # Generate stratified terrestrial points across Eastern + Continental NA (24.5..60N, -126..-55W)
  epa_sf <- if (exists(".load_epa_l3_sf_cached", mode = "function")) .load_epa_l3_sf_cached(env_dir) else NULL
  n_raw <- as.integer(max(4000L, n_grid) * 3L)
  lon_c <- stats::runif(n_raw, -125.0, -56.0); lat_c <- stats::runif(n_raw, 24.5, 58.0)
  ok_l <- if (exists(".is_na_terrestrial_coord", mode = "function")) .is_na_terrestrial_coord(lon_c, lat_c) else rep(TRUE, n_raw)
  lon_c <- lon_c[ok_l]; lat_c <- lat_c[ok_l]
  if (length(lon_c) > as.integer(n_grid)) {
    k_sel <- sample.int(length(lon_c), as.integer(n_grid))
    lon_c <- lon_c[k_sel]; lat_c <- lat_c[k_sel]
  }
  bg_coords <- cbind(longitude = lon_c, latitude = lat_c)
  epa_idx <- rep(NA_integer_, nrow(bg_coords))
  if (!is.null(epa_sf) && requireNamespace("sf", quietly = TRUE)) {
    tryCatch({
      old_s2 <- sf::sf_use_s2(FALSE); on.exit(sf::sf_use_s2(old_s2), add = TRUE)
      pts_sf <- sf::st_as_sf(as.data.frame(bg_coords), coords = c("longitude", "latitude"), crs = 4326L)
      hi <- suppressMessages(sf::st_intersects(pts_sf, epa_sf))
      epa_idx <- vapply(hi, function(v) if (length(v) > 0L) as.integer(v[1L]) else NA_integer_, integer(1L))
    }, error = function(e) NULL)
  }

  bio_cols <- if (exists("WC_BIO_LOOKUP", inherits = TRUE)) unname(get("WC_BIO_LOOKUP", inherits = TRUE)) else paste0("bio", 1:19)
  soil_cols <- c("fine_soil_ph", "fine_soil_sand", "fine_soil_clay", "soil_silt_pct", "ilr_texture_1", "ilr_texture_2", "fine_soil_cec", "fine_cfvo_pct", "fine_bedrock_depth_cm", "lithic_outcrop_index")
  all_cols <- unique(c(bio_cols, soil_cols))

  # Parallel extraction of CHELSA + SOLUS100 rasters across workers (each worker opens its own SpatRaster)
  ext_df <- if (exists(".extract_real_raster_env_at_coords", mode = "function")) {
    tryCatch(.extract_real_raster_env_at_coords(bg_coords, all_cols, env_dir = env_dir), error = function(e) NULL)
  } else NULL
  if (is.null(ext_df) || nrow(ext_df) != nrow(bg_coords)) return(NULL)
  dem_df <- .extract_dem_coarse_bg_metrics(bg_coords, env_dir)
  for (dc in names(dem_df)) ext_df[[dc]] <- dem_df[[dc]]
  if (exists("extract_transboundary_na_substrate_layers", mode = "function")) {
    sub_in <- data.frame(longitude = as.numeric(bg_coords[, 1L]), latitude = as.numeric(bg_coords[, 2L]), stringsAsFactors = FALSE)
    sub_out <- tryCatch(extract_transboundary_na_substrate_layers(sub_in, env_dir = env_dir, demo = FALSE), error = function(e) NULL)
    if (is.data.frame(sub_out) && nrow(sub_out) == nrow(ext_df)) {
      for (sc in c("solus_lithicdpt_q05_cm", "dtb_abs_cm_250m", "r_horizon_prob_250m", "sedimentary_thickness_m", "surficial_material_class", "epa_l4_code")) {
        if (sc %in% names(sub_out)) ext_df[[sc]] <- sub_out[[sc]]
      }
      if ("dtb_abs_cm_250m" %in% names(ext_df)) ext_df$log_dtb_abs_cm <- ifelse(is.finite(suppressWarnings(as.numeric(ext_df$dtb_abs_cm_250m))), log1p(pmax(0.0, as.numeric(ext_df$dtb_abs_cm_250m))), NA_real_)
      if ("sedimentary_thickness_m" %in% names(ext_df)) ext_df$log_sedimentary_thickness_m <- ifelse(is.finite(suppressWarnings(as.numeric(ext_df$sedimentary_thickness_m))), log1p(pmax(0.0, as.numeric(ext_df$sedimentary_thickness_m))), NA_real_)
    }
  }

  # Derived climatic & seepage predictors identical to extract_derived_background_m_predictors
  if (all(c("bio10_mean_temp_warmest_qtr", "bio14_precip_driest_month") %in% names(ext_df))) {
    b10 <- as.numeric(ext_df$bio10_mean_temp_warmest_qtr); b14 <- as.numeric(ext_df$bio14_precip_driest_month)
    b17 <- if ("bio17_precip_driest_qtr" %in% names(ext_df)) as.numeric(ext_df$bio17_precip_driest_qtr) else rep(NA_real_, nrow(ext_df))
    dry_p <- ifelse(is.finite(b17), b17 / 3.0, b14); ok <- is.finite(b10) & is.finite(dry_p)
    ext_df$summer_moisture_deficit_idx <- rep(NA_real_, nrow(ext_df))
    if (any(ok)) ext_df$summer_moisture_deficit_idx[ok] <- round(pmax(4.0, 2.5 * pmax(0.0, b10[ok])) / pmax(dry_p[ok] + 10.0, 5.0), 4)
  }
  if (all(c("bio4_temp_seasonality", "bio6_min_temp_coldest_month") %in% names(ext_df))) {
    b4 <- as.numeric(ext_df$bio4_temp_seasonality); b6 <- as.numeric(ext_df$bio6_min_temp_coldest_month)
    b2 <- if ("bio2_mean_diurnal_range" %in% names(ext_df)) as.numeric(ext_df$bio2_mean_diurnal_range) else rep(NA_real_, nrow(ext_df))
    ok <- is.finite(b4) & is.finite(b6)
    ext_df$maritime_continentality_idx <- rep(NA_real_, nrow(ext_df))
    if (any(ok)) {
      b4_n <- ifelse(stats::median(abs(b4[ok]), na.rm = TRUE) > 50.0, b4 / 100.0, b4); dt <- ifelse(is.finite(b2), pmax(4.0, b2) / 12.0, 1.0)
      ext_df$maritime_continentality_idx[ok] <- round((b6[ok] + 20.0) / pmax(b4_n[ok] * dt[ok], 1.0), 4)
    }
  }
  if ("topo_twi_30m" %in% names(ext_df)) {
    tw <- as.numeric(ext_df$topo_twi_30m); ok_t <- is.finite(tw)
    ext_df$wetland_seepage_index <- rep(NA_real_, nrow(ext_df))
    if (sum(ok_t) >= 5L && stats::sd(tw[ok_t]) > 1e-6) {
      rng <- range(tw[ok_t]); ext_df$wetland_seepage_index[ok_t] <- round(pmin(1.0, pmax(0.0, 0.30 * (tw[ok_t] - rng[1L]) / max(rng[2L] - rng[1L], 1e-6))), 4)
    }
  }
  ok_clim <- is.finite(as.numeric(ext_df[[bio_cols[1L]]]))
  if (sum(ok_clim) < 200L) return(NULL)
  qdf <- cbind(data.frame(longitude = lon_c[ok_clim], latitude = lat_c[ok_clim], epa_l3_idx = epa_idx[ok_clim], stringsAsFactors = FALSE), ext_df[ok_clim, , drop = FALSE])
  obj <- list(df = qdf, version = "v3", n_points = nrow(qdf))
  dir.create(cdir, recursive = TRUE, showWarnings = FALSE)
  tmp_p <- sprintf("%s.%d.tmp", rds_p, Sys.getpid())
  tryCatch({ saveRDS(obj, tmp_p, compress = FALSE); file.rename(tmp_p, rds_p) }, error = function(e) tryCatch(unlink(tmp_p), error = function(e2) NULL))
  if (file.exists(rds_p)) {
    sig <- paste0(as.character(file.info(rds_p)$mtime), "_", as.character(file.info(rds_p)$size))
    assign(rds_p, list(sig = sig, obj = obj), envir = mc)
  }
  message(sprintf("[Step 05 Quadrature Cache] Cached %d terrestrial NA background points -> %s.", nrow(qdf), rds_p))
  obj
}

sample_barve_m_from_quadrature_cache_r <- function(coords_pres, pred_cols, env_dir = "data/environmental", n_bg = 600L, buffer_km = 150.0, seed = 42L, demo = FALSE) {
  qobj <- build_or_load_na_bg_quadrature_r(env_dir = env_dir, demo = demo)
  if (is.null(qobj) || !is.data.frame(qobj$df) || nrow(qobj$df) < 50L) return(NULL)
  qdf <- qobj$df
  if ("log_elevation_m" %in% pred_cols && !("log_elevation_m" %in% names(qdf)) && "elevation_m" %in% names(qdf)) {
    ev_q <- suppressWarnings(as.numeric(qdf$elevation_m))
    qdf$log_elevation_m <- ifelse(is.finite(ev_q), log1p(pmax(0.0, ev_q)), NA_real_)
  }
  if ("log_dtb_abs_cm" %in% pred_cols && !("log_dtb_abs_cm" %in% names(qdf)) && "dtb_abs_cm_250m" %in% names(qdf)) {
    dt_q <- suppressWarnings(as.numeric(qdf$dtb_abs_cm_250m))
    qdf$log_dtb_abs_cm <- ifelse(is.finite(dt_q), log1p(pmax(0.0, dt_q)), NA_real_)
  }
  if ("log_sedimentary_thickness_m" %in% pred_cols && !("log_sedimentary_thickness_m" %in% names(qdf)) && "sedimentary_thickness_m" %in% names(qdf)) {
    sd_q <- suppressWarnings(as.numeric(qdf$sedimentary_thickness_m))
    qdf$log_sedimentary_thickness_m <- ifelse(is.finite(sd_q), log1p(pmax(0.0, sd_q)), NA_real_)
  }
  sh_cols <- intersect(pred_cols, names(qdf))
  if (length(sh_cols) == 0L) return(NULL)
  lon_p <- suppressWarnings(as.numeric(coords_pres[, 1L])); lat_p <- suppressWarnings(as.numeric(coords_pres[, 2L]))
  ok_p <- is.finite(lon_p) & is.finite(lat_p)
  if (!any(ok_p)) return(NULL)
  lon_p <- lon_p[ok_p]; lat_p <- lat_p[ok_p]
  buf_deg <- max(0.35, min(3.5, as.numeric(buffer_km) / 111.32))
  in_box <- (qdf$longitude >= (min(lon_p) - buf_deg)) & (qdf$longitude <= (max(lon_p) + buf_deg)) &
            (qdf$latitude >= (min(lat_p) - buf_deg)) & (qdf$latitude <= (max(lat_p) + buf_deg))
  cand_idx <- which(in_box)
  epa_sf <- if (exists(".load_epa_l3_sf_cached", mode = "function")) .load_epa_l3_sf_cached(env_dir) else NULL
  if (!is.null(epa_sf) && length(cand_idx) >= 20L && requireNamespace("sf", quietly = TRUE)) {
    occ_e <- tryCatch({
      old_s2 <- sf::sf_use_s2(FALSE); on.exit(sf::sf_use_s2(old_s2), add = TRUE)
      pts_sf <- sf::st_as_sf(data.frame(longitude = lon_p, latitude = lat_p), coords = c("longitude", "latitude"), crs = 4326L)
      unique(unlist(suppressMessages(sf::st_intersects(pts_sf, epa_sf))))
    }, error = function(e) integer(0))
    if (length(occ_e) > 0L) {
      in_epa <- cand_idx[qdf$epa_l3_idx[cand_idx] %in% occ_e]
      if (length(in_epa) >= 30L) cand_idx <- in_epa
    }
  }
  if (length(cand_idx) < 20L) return(NULL)
  rng_fn <- function(s, ex) if (exists("with_preserved_rng_seed_r", mode = "function")) with_preserved_rng_seed_r(s, ex) else { set.seed(as.integer(s)); force(ex) }
  sel_idx <- rng_fn(seed, if (length(cand_idx) > as.integer(n_bg)) sample(cand_idx, as.integer(n_bg)) else cand_idx)
  sub_df <- qdf[sel_idx, sh_cols, drop = FALSE]
  avail <- sh_cols[vapply(sh_cols, function(cc) sum(is.finite(sub_df[[cc]])) >= max(15L, as.integer(0.35 * nrow(sub_df))), logical(1L))]
  if (length(avail) == 0L) return(NULL)
  for (cc in avail) { v <- sub_df[[cc]]; m <- stats::median(v[is.finite(v)], na.rm = TRUE); if (is.finite(m)) sub_df[[cc]][!is.finite(v)] <- m }
  X_mat <- as.matrix(sub_df[, avail, drop = FALSE]); storage.mode(X_mat) <- "double"
  ok_r <- rowSums(!is.finite(X_mat)) == 0L
  if (sum(ok_r) < 15L) return(NULL)
  coords_out <- cbind(longitude = as.numeric(qdf$longitude[sel_idx[ok_r]]), latitude = as.numeric(qdf$latitude[sel_idx[ok_r]]))
  list(coords = coords_out, X_bg = X_mat[ok_r, , drop = FALSE], avail_cols = avail, background_source = "Barve_M_Real_Rasters")
}

.step05_resolve_sdm_stack_cache_dir <- function(env_dir = "data/environmental") {
  if (identical(trimws(Sys.getenv("PLANTMATICS_DISABLE_SDM_STACK_CACHE", unset = "")), "1")) return(NULL)
  ovr <- trimws(Sys.getenv("PLANTMATICS_SDM_STACK_CACHE_DIR", unset = ""))
  if (nzchar(ovr)) return(ovr)
  if (is.null(env_dir) || !nzchar(trimws(as.character(env_dir)))) return(NULL)
  e_norm <- tryCatch(normalizePath(env_dir, winslash = "/", mustWork = FALSE), error = function(e) "")
  d_norm <- tryCatch(normalizePath("data", winslash = "/", mustWork = FALSE), error = function(e) "")
  if (!nzchar(e_norm) || !nzchar(d_norm) || !startsWith(e_norm, paste0(d_norm, "/"))) return(NULL)
  file.path(d_norm, ".pipeline_cache", "sdm_region_stacks")
}

load_cached_sdm_stack_r <- function(env_dir, ext_vec, ncols, nrows, kept_vars) {
  cdir <- .step05_resolve_sdm_stack_cache_dir(env_dir)
  if (is.null(cdir) || !requireNamespace("terra", quietly = TRUE)) return(list(stack = NULL, key = NULL))
  raw_key <- paste(
    normalizePath(env_dir, winslash = "/", mustWork = FALSE),
    sprintf("%.3f_%.3f_%.3f_%.3f_%dx%d", as.numeric(ext_vec[1L]), as.numeric(ext_vec[2L]), as.numeric(ext_vec[3L]), as.numeric(ext_vec[4L]), as.integer(ncols), as.integer(nrows)),
    paste(as.character(kept_vars), collapse = ","),
    sep = "|"
  )
  hkey <- if (requireNamespace("digest", quietly = TRUE)) digest::digest(raw_key, algo = "sha256", serialize = FALSE) else sprintf("k_%08x", sum(as.numeric(utf8ToInt(raw_key)) * seq_len(nchar(raw_key))) %% 2147483647)
  tif_p <- file.path(cdir, paste0("sdm_stack_", substr(hkey, 1L, 24L), ".tif"))
  meta_p <- file.path(cdir, paste0("sdm_stack_", substr(hkey, 1L, 24L), ".meta.rds"))
  if (file.exists(tif_p) && file.exists(meta_p)) {
    st <- tryCatch({
      nm <- readRDS(meta_p)
      r <- terra::rast(tif_p)
      if (is.character(nm) && length(nm) == terra::nlyr(r)) { names(r) <- nm; r } else NULL
    }, error = function(e) NULL)
    if (!is.null(st)) return(list(stack = st, key = hkey))
  }
  list(stack = NULL, key = hkey)
}

save_cached_sdm_stack_r <- function(stack_obj, env_dir, hkey) {
  if (is.null(stack_obj) || is.null(hkey) || !nzchar(hkey)) return(invisible(FALSE))
  cdir <- .step05_resolve_sdm_stack_cache_dir(env_dir)
  if (is.null(cdir) || !requireNamespace("terra", quietly = TRUE)) return(invisible(FALSE))
  dir.create(cdir, recursive = TRUE, showWarnings = FALSE)
  stem <- paste0("sdm_stack_", substr(hkey, 1L, 24L))
  tif_p <- file.path(cdir, paste0(stem, ".tif"))
  meta_p <- file.path(cdir, paste0(stem, ".meta.rds"))
  if (file.exists(tif_p) && file.exists(meta_p)) return(invisible(TRUE))
  tmp_tif <- sprintf("%s.%d.tmp.tif", tif_p, Sys.getpid())
  tmp_meta <- sprintf("%s.%d.tmp.rds", meta_p, Sys.getpid())
  ok <- tryCatch({
    terra::writeRaster(stack_obj, filename = tmp_tif, overwrite = TRUE, gdal = c("COMPRESS=DEFLATE", "ZLEVEL=1"))
    saveRDS(names(stack_obj), tmp_meta, compress = FALSE)
    file.rename(tmp_tif, tif_p)
    file.rename(tmp_meta, meta_p)
    TRUE
  }, error = function(e) {
    tryCatch(unlink(c(tmp_tif, tmp_meta)), error = function(e2) NULL)
    FALSE
  })
  invisible(ok)
}
