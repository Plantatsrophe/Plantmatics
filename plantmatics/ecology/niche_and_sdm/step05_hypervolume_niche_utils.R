#!/usr/bin/env Rscript
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/ecology/niche_and_sdm/step05_hypervolume_niche_utils.R
# Project: Plantmatics / Packera Species Delimitation Pipeline (NCU)
# Description:
#   Barve et al. (2011) real-raster accessible background (M) sampling across
#   occupied EPA Level III ecoregions + 150 km terrestrial buffer (zero silent
#   synthetic noise), paired with native R n-dimensional hypervolume niche
#   overlap (5D-6D FAMD Bhattacharyya BC, Mahalanobis D, Sorensen/Jaccard HV,
#   and Mammola & Cardoso 2020 replacement vs. richness beta-decomposition).
# ==============================================================================

.barve_m_epa_cache <- new.env(hash = TRUE, parent = emptyenv())

.load_epa_l3_sf_cached <- function(env_dir = "data/environmental") {
  key <- normalizePath(env_dir, winslash = "/", mustWork = FALSE); hit <- get0(key, envir = .barve_m_epa_cache, inherits = FALSE)
  if (!is.null(hit)) return(hit); if (!requireNamespace("sf", quietly = TRUE)) return(NULL)
  cands <- c(file.path(env_dir, "epa_ecoregions_l3", "us_eco_l3.gpkg"), file.path(env_dir, "epa_ecoregions_l3", "us_eco_l3.geojson"), "data/environmental/epa_ecoregions_l3/us_eco_l3.gpkg")
  hit_p <- cands[file.exists(cands)][1L]; if (is.na(hit_p) || !nzchar(hit_p)) return(NULL)
  res <- tryCatch({ old_s2 <- sf::sf_use_s2(FALSE); on.exit(sf::sf_use_s2(old_s2), add = TRUE); lyr1 <- tryCatch(sf::st_layers(hit_p)$name[1L], error = function(e) NA_character_); sf_raw <- if (!is.na(lyr1) && nzchar(lyr1)) sf::st_read(hit_p, layer = lyr1, quiet = TRUE) else sf::st_read(hit_p, quiet = TRUE); sf::st_transform(sf::st_make_valid(sf_raw), 4326L) }, error = function(e) NULL)
  if (!is.null(res)) assign(key, res, envir = .barve_m_epa_cache); res
}

.sample_barve_m_coords <- function(coords_pres, n_bg = 600L, buffer_km = 150.0, env_dir = "data/environmental", seed = 42L) {
  rng_fn <- function(s, ex) if (exists("with_preserved_rng_seed_r", mode = "function")) with_preserved_rng_seed_r(s, ex) else { set.seed(as.integer(s)); force(ex) }
  rng_fn(seed, {
  lon_p <- suppressWarnings(as.numeric(coords_pres[, 1L])); lat_p <- suppressWarnings(as.numeric(coords_pres[, 2L]))
  ok_p <- is.finite(lon_p) & is.finite(lat_p)
  if (!any(ok_p)) return(matrix(numeric(0), ncol = 2L, dimnames = list(NULL, c("longitude", "latitude"))))
  lon_p <- lon_p[ok_p]; lat_p <- lat_p[ok_p]
  buf_m <- max(35000.0, min(400000.0, as.numeric(buffer_km) * 1000.0))

  epa_sf <- .load_epa_l3_sf_cached(env_dir)
  if (!is.null(epa_sf) && requireNamespace("sf", quietly = TRUE)) {
    bg_sf_xy <- tryCatch({
      old_s2 <- sf::sf_use_s2(FALSE); on.exit(sf::sf_use_s2(old_s2), add = TRUE)
      pts_sf <- sf::st_as_sf(data.frame(longitude = lon_p, latitude = lat_p), coords = c("longitude", "latitude"), crs = 4326L)
      occ_idx <- unique(unlist(suppressMessages(sf::st_intersects(pts_sf, epa_sf))))
      if (length(occ_idx) == 0L) return(NULL)
      epa_occ <- suppressMessages(sf::st_union(epa_sf[occ_idx, , drop = FALSE]))
      hull_buf <- sf::st_transform(sf::st_buffer(sf::st_convex_hull(sf::st_union(sf::st_transform(pts_sf, 5070L))), dist = buf_m), 4326L)
      m_poly <- suppressMessages(sf::st_intersection(epa_occ, hull_buf))
      if (length(m_poly) == 0L || all(sf::st_is_empty(m_poly))) m_poly <- epa_occ
      samp <- sf::st_sample(m_poly, size = as.integer(max(n_bg * 2L, 300L)), type = "random")
      xy <- sf::st_coordinates(samp)
      if (is.matrix(xy) && nrow(xy) >= 20L) {
        colnames(xy) <- c("longitude", "latitude")
        xy[, c("longitude", "latitude"), drop = FALSE]
      } else NULL
    }, error = function(e) NULL)
    if (!is.null(bg_sf_xy) && nrow(bg_sf_xy) >= 20L) {
      if (nrow(bg_sf_xy) > as.integer(n_bg)) bg_sf_xy <- bg_sf_xy[sample.int(nrow(bg_sf_xy), as.integer(n_bg)), , drop = FALSE]
      return(bg_sf_xy)
    }
  }

  # Terrestrial buffer fallback (e.g., boreal Canadian vouchers outside US EPA L3)
  nc <- max(as.integer(n_bg) * 6L, 600L); si <- sample.int(length(lon_p), nc, replace = TRUE)
  br <- stats::runif(nc, 0.0, 2.0 * pi); rk <- sqrt(stats::runif(nc, 25.0, max(50.0, as.numeric(buffer_km))^2))
  cand <- cbind(
    longitude = lon_p[si] + (rk * sin(br)) / pmax(20.0, 111.32 * cos(lat_p[si] * pi / 180.0)),
    latitude = lat_p[si] + (rk * cos(br)) / 111.32
  )
  is_land <- if (exists(".is_na_terrestrial_coord", mode = "function")) .is_na_terrestrial_coord(cand[, 1L], cand[, 2L]) else rep(TRUE, nrow(cand))
  keep <- which(is_land)
  if (length(keep) < 20L) keep <- seq_len(nrow(cand))
  if (length(keep) > as.integer(n_bg)) keep <- sample(keep, as.integer(n_bg))
  cand[keep, , drop = FALSE]
  })
}

.extract_real_raster_env_at_coords <- function(bg_coords, pred_cols, env_dir = "data/environmental") {
  n_b <- nrow(bg_coords)
  if (n_b == 0L || length(pred_cols) == 0L || !requireNamespace("terra", quietly = TRUE)) return(NULL)
  if (is.null(env_dir) || !nzchar(env_dir) || !dir.exists(env_dir)) return(NULL)
  pts_v <- terra::vect(as.data.frame(bg_coords), geom = c("longitude", "latitude"), crs = "EPSG:4326")
  out <- as.data.frame(matrix(NA_real_, nrow = n_b, ncol = length(pred_cols)))
  colnames(out) <- pred_cols

  ext_one <- function(rp) {
    tryCatch({
      r <- terra::rast(rp)
      pv <- if (!terra::same.crs(r, pts_v)) terra::project(pts_v, terra::crs(r)) else pts_v
      as.numeric(terra::extract(r, pv)[[2L]])
    }, error = function(e) rep(NA_real_, n_b))
  }

  # 1. Climate layers (prefer CHELSA v2.1 1 km, fallback WorldClim)
  bio_req <- intersect(pred_cols, grep("^bio[0-9]+_", pred_cols, value = TRUE))
  if (length(bio_req) > 0L) {
    chelsa_d <- file.path(env_dir, "climate_chelsa_1km")
    clim_f <- if (dir.exists(chelsa_d)) list.files(chelsa_d, pattern = "\\.(tif|tiff)$", full.names = TRUE, ignore.case = TRUE) else character(0)
    if (length(clim_f) < 19L) clim_f <- list.files(file.path(env_dir, "climate"), pattern = "bio.*\\.(tif|tiff)$", full.names = TRUE, recursive = TRUE, ignore.case = TRUE)
    for (bc in bio_req) {
      bnum <- sub("^bio([0-9]+)_.*$", "\\1", bc)
      hit <- clim_f[grepl(sprintf("bio[_.-]?0?%s(_|\\.)", bnum), basename(clim_f), ignore.case = TRUE)]
      if (length(hit) > 0L) out[[bc]] <- ext_one(hit[1L])
    }
  }

  # 2. SOLUS100 100 m soil & bedrock layers
  sol_d <- file.path(env_dir, "solus_100m")
  if (dir.exists(sol_d)) {
    sf_t <- list.files(sol_d, pattern = "\\.(tif|tiff)$", full.names = TRUE, ignore.case = TRUE); bn_s <- basename(sf_t)
    sol_map <- list(fine_soil_ph = list(pat = "^ph1to1h2o_5_cm", sc = 100.0), fine_soil_sand = list(pat = "^sandtotal_5_cm", sc = 1.0), fine_soil_clay = list(pat = "^claytotal_5_cm", sc = 1.0), soil_silt_pct = list(pat = "^silttotal_5_cm", sc = 1.0), fine_soil_cec = list(pat = "^cec7_5_cm", sc = 10.0), fine_cfvo_pct = list(pat = "^fragvol_5_cm", sc = 1.0), fine_bedrock_depth_cm = list(pat = "anylithicdpt", sc = 1.0))
    for (nm in intersect(names(sol_map), pred_cols)) {
      hit <- sf_t[grepl(sol_map[[nm]]$pat, bn_s, ignore.case = TRUE)]
      if (length(hit) > 0L) { vv <- ext_one(hit[1L]); if (sol_map[[nm]]$sc > 1.0) { fin <- vv[is.finite(vv)]; if (length(fin) > 0L && stats::median(fin) > (if (nm == "fine_soil_ph") 14.5 else 90.0)) vv <- vv / sol_map[[nm]]$sc }; out[[nm]] <- vv }
    }
    if (any(c("ilr_texture_1", "ilr_texture_2") %in% pred_cols) && exists("compute_soil_texture_log_ratios", mode = "function")) {
      sa_h <- sf_t[grepl("^sandtotal_5_cm", bn_s, ignore.case = TRUE)]; cl_h <- sf_t[grepl("^claytotal_5_cm", bn_s, ignore.case = TRUE)]; si_h <- sf_t[grepl("^silttotal_5_cm", bn_s, ignore.case = TRUE)]
      if (length(sa_h) > 0L && length(cl_h) > 0L) { ilr <- compute_soil_texture_log_ratios(ext_one(sa_h[1L]), ext_one(cl_h[1L]), silt_pct = if (length(si_h) > 0L) ext_one(si_h[1L]) else NULL); if ("ilr_texture_1" %in% pred_cols) out$ilr_texture_1 <- ilr$ilr_texture_1; if ("ilr_texture_2" %in% pred_cols) out$ilr_texture_2 <- ilr$ilr_texture_2 }
    }
    if ("lithic_outcrop_index" %in% pred_cols && ("fine_bedrock_depth_cm" %in% names(out) || length(sf_t[grepl("anylithicdpt", bn_s, ignore.case = TRUE)]) > 0L)) {
      bd_v <- if ("fine_bedrock_depth_cm" %in% names(out) && any(is.finite(out$fine_bedrock_depth_cm))) out$fine_bedrock_depth_cm else ext_one(sf_t[grepl("anylithicdpt", bn_s, ignore.case = TRUE)][1L])
      out$lithic_outcrop_index <- pmin(1.0, pmax(0.0, 1.0 - log1p(pmax(0.0, bd_v)) / log1p(200.0)))
    }
  }

  # 3. 3DEP 30 m elevation & slope from local tiles
  if (any(c("elevation_m", "topo_slope_deg") %in% pred_cols)) {
    dem_d <- file.path(env_dir, "dem_3dep_30m")
    if (dir.exists(dem_d)) {
      df_t <- list.files(dem_d, pattern = "^[NS][0-9]{2}[EW][0-9]{3}\\.tif$", full.names = TRUE, ignore.case = TRUE)
      if (length(df_t) > 0L) {
        stems <- toupper(sub("\\.tif$", "", basename(df_t), ignore.case = TRUE)); tmap <- stats::setNames(df_t, stems)
        pt_t <- sprintf("%s%02d%s%03d", ifelse(floor(bg_coords[, 2L]) >= 0, "N", "S"), abs(as.integer(floor(bg_coords[, 2L]))),
                        ifelse(floor(bg_coords[, 1L]) >= 0, "E", "W"), abs(as.integer(floor(bg_coords[, 1L]))))
        for (tid in intersect(unique(pt_t), names(tmap))) {
          ri <- which(pt_t == tid)
          r_d <- tryCatch(terra::rast(tmap[[tid]]), error = function(e) NULL); if (is.null(r_d)) next
          pv_i <- terra::vect(as.data.frame(bg_coords[ri, , drop = FALSE]), geom = c("longitude", "latitude"), crs = "EPSG:4326")
          if ("elevation_m" %in% pred_cols) out$elevation_m[ri] <- tryCatch(as.numeric(terra::extract(r_d, pv_i)[[2L]]), error = function(e) rep(NA_real_, length(ri)))
          if ("topo_slope_deg" %in% pred_cols) {
            sl_v <- tryCatch({ ex <- terra::ext(pv_i); rc <- terra::crop(r_d, terra::ext(ex[1]-0.02, ex[2]+0.02, ex[3]-0.02, ex[4]+0.02)); as.numeric(terra::extract(terra::terrain(rc, v = "slope", unit = "degrees"), pv_i)[[2L]]) }, error = function(e) rep(NA_real_, length(ri)))
            out$topo_slope_deg[ri] <- sl_v
          }
        }
      }
    }
  }
  out
}

sample_barve_accessible_background_m <- function(coords_pres, pred_cols, env_dir = "data/environmental", n_bg = 600L, buffer_km = 150.0, seed = 42L, target_group_coords = NULL, demo = FALSE) {
  if (isTRUE(demo)) return(NULL)
  if (is.null(target_group_coords) && exists("sample_barve_m_from_quadrature_cache_r", mode = "function")) {
    q_hit <- tryCatch(sample_barve_m_from_quadrature_cache_r(coords_pres, pred_cols, env_dir = env_dir, n_bg = n_bg, buffer_km = buffer_km, seed = seed, demo = demo), error = function(e) NULL)
    if (!is.null(q_hit) && is.matrix(q_hit$X_bg) && nrow(q_hit$X_bg) >= 15L && ncol(q_hit$X_bg) >= 1L) return(q_hit)
  }
  bg_coords <- if (!is.null(target_group_coords) && is.matrix(target_group_coords) && nrow(target_group_coords) >= 40L) {
    rng_fn <- function(s, ex) if (exists("with_preserved_rng_seed_r", mode = "function")) with_preserved_rng_seed_r(s, ex) else { set.seed(as.integer(s)); force(ex) }
    rng_fn(seed, { nr <- nrow(target_group_coords); target_group_coords[sample.int(nr, min(nr, as.integer(n_bg))), , drop = FALSE] })
  } else .sample_barve_m_coords(coords_pres, n_bg = n_bg, buffer_km = buffer_km, env_dir = env_dir, seed = seed)
  if (nrow(bg_coords) < 15L) return(NULL)
  X_bg_df <- if (!is.null(target_group_coords) && exists("lookup_sqlite_env_for_coords_r", mode = "function")) {
    tryCatch(lookup_sqlite_env_for_coords_r(bg_coords, pred_cols, env_dir = env_dir), error = function(e) NULL)
  } else NULL
  if (is.null(X_bg_df)) X_bg_df <- if (exists("extract_derived_background_m_predictors", mode = "function")) { ext_d <- tryCatch(extract_derived_background_m_predictors(bg_coords, pred_cols, env_dir = env_dir), error = function(e) NULL); if (is.list(ext_d)) ext_d$X_bg_df else NULL } else .extract_real_raster_env_at_coords(bg_coords, pred_cols, env_dir = env_dir)
  if (is.null(X_bg_df)) return(NULL)
  avail <- pred_cols[vapply(pred_cols, function(cc) sum(is.finite(X_bg_df[[cc]])) >= max(15L, as.integer(0.35 * nrow(X_bg_df))), logical(1))]
  if (length(avail) == 0L) return(NULL)
  for (cc in avail) { v <- X_bg_df[[cc]]; m <- stats::median(v[is.finite(v)], na.rm = TRUE); if (is.finite(m)) X_bg_df[[cc]][!is.finite(v)] <- m }
  X_mat <- as.matrix(X_bg_df[, avail, drop = FALSE]); storage.mode(X_mat) <- "double"; ok_r <- rowSums(!is.finite(X_mat)) == 0L
  if (sum(ok_r) < 15L) return(NULL)
  list(coords = bg_coords[ok_r, , drop = FALSE], X_bg = X_mat[ok_r, , drop = FALSE], avail_cols = avail, background_source = "Barve_M_Real_Rasters")
}

.regularized_cov_nd <- function(X, w = NULL) {
  X <- as.matrix(X); storage.mode(X) <- "double"; d <- ncol(X)
  S <- if (nrow(X) >= 3L) {
    if (!is.null(w) && length(w) == nrow(X) && sum(w, na.rm = TRUE) > 1e-8) {
      wn <- as.numeric(w); wn[!is.finite(wn) | wn <= 0.0] <- 0.0; wn <- wn / sum(wn)
      Xc <- sweep(X, 2L, colSums(X * wn), "-"); den <- max(1e-6, 1.0 - sum(wn^2)); crossprod(Xc * sqrt(wn)) / den
    } else stats::cov(X)
  } else diag(1.0, d)
  S[!is.finite(S)] <- 0.0; dg <- pmax(diag(S), 1e-4)
  0.90 * S + 0.10 * diag(dg, d, d) + diag(1e-4, d, d)
}

.fit_hv_gmm_comps <- function(X, allow_mix = FALSE, G_cand = 1:2, w = NULL) {
  d <- ncol(X)
  w_mu <- function(Xm, wm) if (!is.null(wm) && length(wm) == nrow(Xm) && sum(wm) > 1e-8) colSums(Xm * (wm / sum(wm))) else colMeans(Xm)
  mk1 <- function(Xm, wm = NULL) { S <- .regularized_cov_nd(Xm, wm); iS <- tryCatch(solve(S), error = function(e) solve(S + diag(1e-3, d))); list(list(pi = 1.0, mu = w_mu(Xm, wm), S = S, invS = iS, ldet = as.numeric(determinant(S, logarithm = TRUE)$modulus))) }
  if (!isTRUE(allow_mix) || max(G_cand) < 2L || nrow(X) < max(16L, 3L * d) || !requireNamespace("mclust", quietly = TRUE)) return(mk1(X, w))
  f1 <- tryCatch(mclust::Mclust(X, G = 1L, verbose = FALSE), error = function(e) NULL)
  f2 <- tryCatch(mclust::Mclust(X, G = 2L, verbose = FALSE), error = function(e) NULL)
  if (is.null(f1) || is.null(f2) || !is.finite(f1$bic) || !is.finite(f2$bic) || (f2$bic - f1$bic) < 10.0) return(mk1(X, w))
  cl <- as.integer(f2$classification); tb <- table(cl)
  if (length(tb) < 2L || min(tb) < max(4L, d + 1L)) return(mk1(X, w))
  lapply(1:2, function(g) { ig <- which(cl == g); Xg <- X[ig, , drop = FALSE]; wg <- if (!is.null(w)) w[ig] else NULL; S <- .regularized_cov_nd(Xg, wg); iS <- tryCatch(solve(S), error = function(e) solve(S + diag(1e-3, d))); list(pi = nrow(Xg) / nrow(X), mu = w_mu(Xg, wg), S = S, invS = iS, ldet = as.numeric(determinant(S, logarithm = TRUE)$modulus)) })
}

.compute_analytical_bc_nd <- function(X1, X2, w1 = NULL, w2 = NULL) {
  X1 <- as.matrix(X1); X2 <- as.matrix(X2); storage.mode(X1) <- "double"; storage.mode(X2) <- "double"; d <- ncol(X1)
  if (nrow(X1) < 3L || nrow(X2) < 3L || d < 1L) return(list(BC_nd = NA_real_, Mahal_D_nd = NA_real_))
  m1 <- if (!is.null(w1) && length(w1) == nrow(X1) && sum(w1) > 1e-8) colSums(X1 * (w1 / sum(w1))) else colMeans(X1)
  m2 <- if (!is.null(w2) && length(w2) == nrow(X2) && sum(w2) > 1e-8) colSums(X2 * (w2 / sum(w2))) else colMeans(X2)
  dm <- m1 - m2; S1 <- .regularized_cov_nd(X1, w1); S2 <- .regularized_cov_nd(X2, w2); S <- 0.5 * (S1 + S2)
  invS <- tryCatch(solve(S), error = function(e) solve(S + diag(1e-3, d))); q_form <- max(0.0, as.numeric(t(dm) %*% invS %*% dm))
  detS <- as.numeric(determinant(S, logarithm = TRUE)$modulus); det1 <- as.numeric(determinant(S1, logarithm = TRUE)$modulus); det2 <- as.numeric(determinant(S2, logarithm = TRUE)$modulus)
  bc_val <- max(0.0, min(1.0, exp(-(0.125 * q_form + 0.5 * (detS - 0.5 * det1 - 0.5 * det2)))))
  list(BC_nd = bc_val, Mahal_D_nd = sqrt(q_form))
}

compute_nd_hypervolume_overlap <- function(X1, X2, n_mc = 4000L, seed = 42L, allow_mixture = FALSE, G = 1:2, w1 = NULL, w2 = NULL) {
  X1 <- as.matrix(X1); X2 <- as.matrix(X2); storage.mode(X1) <- "double"; storage.mode(X2) <- "double"; d <- ncol(X1)
  if (nrow(X1) < 3L || nrow(X2) < 3L || d < 1L) return(list(BC_nd = NA_real_, Mahal_D_nd = NA_real_, Sorensen_HV = NA_real_, Jaccard_HV = NA_real_, HV_Beta_Total = NA_real_, HV_Beta_Repl = NA_real_, HV_Beta_Rich = NA_real_))
  ab <- .compute_analytical_bc_nd(X1, X2, w1 = w1, w2 = w2); bc_val <- ab$BC_nd; mahal_d <- ab$Mahal_D_nd

  os <- if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) get(".Random.seed", envir = .GlobalEnv) else NULL
  set.seed(as.integer(seed)); on.exit({ if (!is.null(os)) assign(".Random.seed", os, envir = .GlobalEnv) }, add = TRUE)
  chi_cut <- stats::qchisq(0.95, df = d); n_half <- max(500L, as.integer(round(n_mc / 2L)))
  c1 <- .fit_hv_gmm_comps(X1, allow_mixture, G, w1); c2 <- .fit_hv_gmm_comps(X2, allow_mixture, G, w2)
  sample_ell <- function(mu, Sm, n_s) {
    eg <- eigen(Sm, symmetric = TRUE); L <- eg$vectors %*% diag(sqrt(pmax(eg$values, 1e-6)), d, d)
    Z <- matrix(stats::rnorm(n_s * d), nrow = n_s, ncol = d); r_u <- (stats::runif(n_s)^(1.0 / d)) * sqrt(chi_cut)
    sweep((sweep(Z, 1L, sqrt(pmax(rowSums(Z^2), 1e-12)), "/") * r_u) %*% t(L), 2L, mu, "+")
  }
  in_union <- function(P, comps) {
    cnt <- integer(nrow(P))
    for (cp in comps) { dfp <- sweep(P, 2L, cp$mu, "-"); cnt <- cnt + as.integer(rowSums((dfp %*% cp$invS) * dfp) <= chi_cut) }
    cnt
  }
  v_ref <- max(c(vapply(c1, function(cp) 0.5 * cp$ldet, numeric(1)), vapply(c2, function(cp) 0.5 * cp$ldet, numeric(1))))
  eval_hv <- function(comps) {
    ng <- max(250L, as.integer(ceiling(n_half / length(comps)))); Ps <- list(); ws <- numeric(0)
    for (cp in comps) { Pg <- sample_ell(cp$mu, cp$S, ng); v_g <- exp(0.5 * cp$ldet - v_ref); ov <- pmax(1L, in_union(Pg, comps)); Ps[[length(Ps) + 1L]] <- Pg; ws <- c(ws, rep(v_g / ng, ng) / ov) }
    list(P = do.call(rbind, Ps), w = ws, V = sum(ws))
  }
  H1 <- eval_hv(c1); H2 <- eval_hv(c2); V1_rel <- H1$V; V2_rel <- H2$V
  V_int <- max(0.0, min(V1_rel, V2_rel, 0.5 * (sum(H1$w[in_union(H1$P, c2) > 0L]) + sum(H2$w[in_union(H2$P, c1) > 0L]))))
  if (length(c1) > 1L || length(c2) > 1L) {
    dens_m <- function(P, comps) { out <- numeric(nrow(P)); for (cp in comps) { dfp <- sweep(P, 2L, cp$mu, "-"); out <- out + cp$pi * exp(-0.5 * (d * log(2.0 * pi) + cp$ldet + rowSums((dfp %*% cp$invS) * dfp))) }; pmax(out, 1e-300) }
    g1 <- sample.int(length(c1), n_half, replace = TRUE, prob = vapply(c1, `[[`, numeric(1), "pi"))
    Pm <- do.call(rbind, lapply(seq_along(c1), function(g) { ng <- sum(g1 == g); if (ng == 0L) return(NULL); eg <- eigen(c1[[g]]$S, symmetric = TRUE); sweep(matrix(stats::rnorm(ng * d), ng, d) %*% t(eg$vectors %*% diag(sqrt(pmax(eg$values, 1e-6)), d, d)), 2L, c1[[g]]$mu, "+") }))
    bc_val <- max(0.0, min(1.0, mean(sqrt(dens_m(Pm, c2) / dens_m(Pm, c1)))))
  }
  V_uni <- max(1e-9, V1_rel + V2_rel - V_int)
  list(BC_nd = round(bc_val, 4), Mahal_D_nd = round(mahal_d, 3), Sorensen_HV = round(max(0.0, min(1.0, (2.0 * V_int) / max(1e-9, V1_rel + V2_rel))), 4),
       Jaccard_HV = round(max(0.0, min(1.0, V_int / V_uni)), 4), HV_Beta_Total = round(max(0.0, min(1.0, 1.0 - V_int / V_uni)), 4),
       HV_Beta_Repl = round(max(0.0, min(1.0, (2.0 * min(max(0.0, V1_rel - V_int), max(0.0, V2_rel - V_int))) / V_uni)), 4),
       HV_Beta_Rich = round(max(0.0, min(1.0, abs(V1_rel - V2_rel) / V_uni)), 4))
}

run_nd_hypervolume_niche_tests <- function(
  df,
  num_cols,
  cat_cols = character(0),
  group_col = "analysis_group",
  env_dir = NULL,
  n_perm = 199L,
  max_dims = 5L,
  seed = 42L,
  demo = FALSE,
  precomputed_bg = NULL
) {
  if (is.null(df) || !is.data.frame(df) || nrow(df) < 10L || !(group_col %in% names(df))) return(data.frame())
  grp <- trimws(as.character(df[[group_col]]))
  ok_g <- !is.na(grp) & nzchar(grp) & !(tolower(grp) %in% c("unknown", "na", "none"))
  tb <- table(grp[ok_g]); valid_g <- names(tb[tb >= 5L])
  if (length(valid_g) < 2L) return(data.frame())
  idx <- which(ok_g & (grp %in% valid_g)); sub_d <- df[idx, , drop = FALSE]; g_sub <- grp[idx]

  nc_ok <- intersect(num_cols, names(sub_d))
  nc_ok <- nc_ok[vapply(nc_ok, function(cc) { v <- suppressWarnings(as.numeric(sub_d[[cc]])); f <- is.finite(v); sum(f) >= max(5L, as.integer(0.40 * nrow(sub_d))) && is.finite(stats::sd(v[f])) && stats::sd(v[f]) > 1e-8 }, logical(1))]
  if (length(nc_ok) < 2L) return(data.frame())
  X_df <- data.frame(row.names = seq_len(nrow(sub_d)))
  for (cc in nc_ok) {
    v <- suppressWarnings(as.numeric(sub_d[[cc]])); med <- stats::median(v[is.finite(v)], na.rm = TRUE)
    v[!is.finite(v)] <- if (is.finite(med)) med else 0.0; X_df[[cc]] <- v
  }
  cc_ok <- character(0)
  for (cc in intersect(cat_cols, names(sub_d))) {
    fc <- trimws(as.character(sub_d[[cc]])); fc[is.na(fc) | !nzchar(fc)] <- if (identical(cc, "nwi_wetland_system")) "Upland" else "Unknown"
    if (length(unique(fc)) >= 2L && sum(table(fc) >= 3L) >= 2L) { X_df[[cc]] <- factor(fc); cc_ok <- c(cc_ok, cc) }
  }

  if (exists(".build_mixed_famd_or_pca_coords", mode = "function")) {
    m_res <- .build_mixed_famd_or_pca_coords(
      X_df, nc_ok, cc_ok, min_dims = 2L, max_dims = as.integer(max_dims),
      var_target = NULL, famd_max_ncp = as.integer(max_dims), pca_max_dims = as.integer(max_dims)
    )
    ord_coords <- m_res$coords; var_2d <- m_res$var_2d; var_nd <- m_res$var_nd; n_dims <- m_res$n_dims
  } else {
    ord_coords <- NULL; var_2d <- NA_real_; var_nd <- NA_real_; n_dims <- 2L
    if (length(cc_ok) >= 1L && requireNamespace("FactoMineR", quietly = TRUE)) {
      famd_res <- tryCatch(FactoMineR::FAMD(X_df, ncp = min(as.integer(max_dims), ncol(X_df)), graph = FALSE), error = function(e) NULL)
      if (!is.null(famd_res) && is.matrix(famd_res$ind$coord)) {
        n_dims <- min(as.integer(max_dims), ncol(famd_res$ind$coord)); ord_coords <- famd_res$ind$coord[, seq_len(n_dims), drop = FALSE]
        var_2d <- round(as.numeric(famd_res$eig[min(2L, nrow(famd_res$eig)), 3L]), 2); var_nd <- round(as.numeric(famd_res$eig[min(n_dims, nrow(famd_res$eig)), 3L]), 2)
      }
    }
    if (is.null(ord_coords)) {
      pca <- stats::prcomp(X_df[, nc_ok, drop = FALSE], center = TRUE, scale. = TRUE)
      n_dims <- min(as.integer(max_dims), ncol(pca$x)); ord_coords <- pca$x[, seq_len(n_dims), drop = FALSE]
      cp <- cumsum(pca$sdev^2) / max(1e-9, sum(pca$sdev^2)) * 100.0; var_2d <- round(cp[min(2L, length(cp))], 2); var_nd <- round(cp[min(n_dims, length(cp))], 2)
    }
  }

  # Accessible-M inverse-availability density weighting & gathering/spatial-deme permutation blocks
  w_inv <- rep(1.0, nrow(sub_d))
  lon_s <- if ("longitude" %in% names(sub_d)) suppressWarnings(as.numeric(sub_d$longitude)) else if ("decimalLongitude" %in% names(sub_d)) suppressWarnings(as.numeric(sub_d$decimalLongitude)) else rep(NA_real_, nrow(sub_d))
  lat_s <- if ("latitude" %in% names(sub_d)) suppressWarnings(as.numeric(sub_d$latitude)) else if ("decimalLatitude" %in% names(sub_d)) suppressWarnings(as.numeric(sub_d$decimalLatitude)) else rep(NA_real_, nrow(sub_d))
  has_geo_s <- is.finite(lon_s) & is.finite(lat_s)
  if (!isTRUE(demo) && !is.null(env_dir) && nzchar(env_dir) && dir.exists(env_dir) && sum(has_geo_s) >= 8L) {
    bm_hv <- if (!is.null(precomputed_bg) && is.matrix(precomputed_bg$X_bg) && nrow(precomputed_bg$X_bg) >= 30L) precomputed_bg else tryCatch(sample_barve_accessible_background_m(cbind(lon_s[has_geo_s], lat_s[has_geo_s]), nc_ok, env_dir = env_dir, n_bg = 600L, seed = seed, demo = FALSE), error = function(e) NULL)
    if (!is.null(bm_hv) && is.matrix(bm_hv$X_bg) && nrow(bm_hv$X_bg) >= 30L) {
      sh_m <- intersect(nc_ok, colnames(bm_hv$X_bg))
      if (length(sh_m) >= 2L) {
        Xo <- as.matrix(X_df[, sh_m, drop = FALSE]); Xm <- bm_hv$X_bg[, sh_m, drop = FALSE]
        mu_m <- colMeans(Xm); sd_m <- pmax(apply(Xm, 2L, stats::sd), 1e-6)
        Zo <- sweep(sweep(Xo, 2L, mu_m, "-"), 2L, sd_m, "/"); Zm <- sweep(sweep(Xm, 2L, mu_m, "-"), 2L, sd_m, "/")
        h_bw <- nrow(Zm)^(-1.0 / (ncol(Zm) + 4.0))
        d2_om <- pmax(0.0, outer(rowSums(Zo^2), rowSums(Zm^2), "+") - 2.0 * tcrossprod(Zo, Zm))
        f_m <- rowMeans(exp(-0.5 * d2_om / max(h_bw^2, 1e-4)))
        q05 <- max(1e-12, as.numeric(stats::quantile(f_m, 0.05, na.rm = TRUE)))
        w_raw <- 1.0 / pmax(f_m, q05); w_inv <- pmin(4.0, pmax(0.25, w_raw / max(mean(w_raw), 1e-8)))
      }
    }
  }
  blk_s <- ifelse(has_geo_s, paste0(floor(lat_s / 0.08983), "_", floor(lon_s / (0.08983 / pmax(0.25, cos(lat_s * pi / 180.0))))), paste0("r_", seq_len(nrow(sub_d))))
  if ("exsiccatae_key" %in% names(sub_d)) { ek <- trimws(as.character(sub_d$exsiccatae_key)); has_ek <- !is.na(ek) & nzchar(ek); blk_s[has_ek] <- paste0("ex_", ek[has_ek]) }

  pairs_list <- list()
  for (i in seq_len(length(valid_g) - 1L)) for (j in seq(i + 1L, length(valid_g))) pairs_list[[length(pairs_list) + 1L]] <- c(valid_g[i], valid_g[j])
  rng_fn <- function(s, ex) if (exists("with_preserved_rng_seed_r", mode = "function")) with_preserved_rng_seed_r(s, ex) else { set.seed(as.integer(s)); force(ex) }
  allow_mix_sym <- FALSE
  eval_pair <- function(pr_idx) {
    t1 <- pairs_list[[pr_idx]][1L]; t2 <- pairs_list[[pr_idx]][2L]
    i1 <- which(g_sub == t1); i2 <- which(g_sub == t2)
    X1 <- ord_coords[i1, , drop = FALSE]; X2 <- ord_coords[i2, , drop = FALSE]; w1 <- w_inv[i1]; w2 <- w_inv[i2]
    obs <- compute_nd_hypervolume_overlap(X1, X2, n_mc = 3000L, seed = seed + pr_idx, allow_mixture = allow_mix_sym, w1 = w1, w2 = w2)
    p_eq <- if (as.integer(n_perm) <= 0L) NA_real_ else {
      n_p <- max(19L, as.integer(n_perm)); X_pool <- rbind(X1, X2); w_pool <- c(w1, w2); n1 <- nrow(X1); n_tot <- nrow(X_pool)
      pb_vec <- c(blk_s[i1], blk_s[i2]); u_pb <- unique(pb_vec); blk_idx <- split(seq_len(n_tot), pb_vec)
      s1_list <- rng_fn(as.integer(seed + pr_idx * 31L), lapply(seq_len(n_p), function(b) {
        if (length(u_pb) >= 4L) {
          ord_b <- sample(u_pb); s1 <- integer(0)
          for (bk in ord_b) { cand <- c(s1, blk_idx[[bk]]); if (length(s1) >= 3L && abs(length(cand) - n1) > abs(length(s1) - n1)) break; s1 <- cand; if (length(s1) >= (n_tot - 3L)) break }
          if (length(s1) >= 3L && (n_tot - length(s1)) >= 3L) return(s1)
        }
        sample.int(n_tot, n1)
      }))
      ev_perm <- function(b) {
        s1 <- s1_list[[b]]; s2 <- setdiff(seq_len(n_tot), s1)
        if (!isTRUE(allow_mix_sym)) return(round(.compute_analytical_bc_nd(X_pool[s1, , drop = FALSE], X_pool[s2, , drop = FALSE], w1 = w_pool[s1], w2 = w_pool[s2])$BC_nd, 4))
        compute_nd_hypervolume_overlap(X_pool[s1, , drop = FALSE], X_pool[s2, , drop = FALSE], n_mc = 400L, seed = seed + b, allow_mixture = allow_mix_sym, w1 = w_pool[s1], w2 = w_pool[s2])$BC_nd
      }
      nw_p <- if (n_p >= 2L && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(64L, n_p) else 1L
      perm_bc <- if (nw_p > 1L && exists("plantmatics_par_lapply", mode = "function")) unlist(plantmatics_par_lapply(seq_len(n_p), ev_perm, mc.cores = nw_p), use.names = FALSE) else vapply(seq_len(n_p), ev_perm, numeric(1))
      round((sum(perm_bc <= obs$BC_nd, na.rm = TRUE) + 1.0) / (sum(is.finite(perm_bc)) + 1.0), 4)
    }
    data.frame(
      Pair = paste0(t1, " vs ", t2), Taxon1 = t1, Taxon2 = t2,
      HV_Dims = n_dims, Var_2D_Pct = var_2d, Var_ND_Pct = var_nd,
      BC_5D = obs$BC_nd, Mahal_D_5D = obs$Mahal_D_nd,
      Sorensen_HV = obs$Sorensen_HV, Jaccard_HV = obs$Jaccard_HV,
      HV_Beta_Total = obs$HV_Beta_Total, HV_Beta_Repl = obs$HV_Beta_Repl, HV_Beta_Rich = obs$HV_Beta_Rich,
      p_equiv_5D = p_eq, stringsAsFactors = FALSE
    )
  }
  nw <- if (length(pairs_list) >= 2L && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(64L, length(pairs_list)) else 1L
  if (nw > 1L) gc(FALSE)
  res_l <- if (nw > 1L && exists("plantmatics_par_lapply", mode = "function")) plantmatics_par_lapply(seq_along(pairs_list), eval_pair, mc.cores = nw) else lapply(seq_along(pairs_list), eval_pair)
  do.call(rbind, res_l)
}
