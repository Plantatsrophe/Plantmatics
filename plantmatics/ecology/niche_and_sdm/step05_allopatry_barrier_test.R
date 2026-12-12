#!/usr/bin/env Rscript
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/ecology/niche_and_sdm/step05_allopatry_barrier_test.R
# Project: Plantmatics Species Delimitation & Morphometrics Pipeline (NCU)
# Description:
#   Scale-Free Biological Allopatry Test replacing arbitrary 150 to 250 km
#   distance cutoffs across Steps 04, 05, 06, and Stage 6:
#     1. Zahn (1971) scale-free local depth-2 MST edge discontinuity relative
#        to each taxon's own deme spacing.
#     2. Phillips et al. (2009) congeneric target-group absence test querying
#        non-centroid Packera vouchers inside the intervening gap corridor
#        (deduplicated to 10 km demes) via exact binomial probability
#        p_TG = (1 - pi_focal)^N_TG < 0.05.
#     3. Anderson, Gomez-Laverde & Peterson (2002) intervening habitat
#        suitability trough check across na_bg_quadrature_v3.rds corridor points.
#   Pure POSIX ERE compliant (zero Perl escapes); synchronous = NULL on SQLite.
# ==============================================================================

if (!exists(".allopatry_tg_mem_cache", envir = .GlobalEnv, inherits = FALSE)) {
  assign(".allopatry_tg_mem_cache", new.env(hash = TRUE, parent = emptyenv()), envir = .GlobalEnv)
}
if (!exists("build_or_load_na_bg_quadrature_r", mode = "function") && file.exists("plantmatics/ecology/niche_and_sdm/step05_bg_quadrature_cache.R")) {
  tryCatch(source("plantmatics/ecology/niche_and_sdm/step05_bg_quadrature_cache.R"), error = function(e) NULL)
}

ALLOPATRY_SUITABILITY_COLS <- c(
  "bio1_temp_mean", "bio4_temp_seasonality", "bio12_precip_annual",
  "bio10_mean_temp_warmest_qtr", "bio14_precip_driest_month",
  "fine_soil_ph", "fine_soil_sand", "fine_bedrock_depth_cm",
  "lithic_outcrop_index", "log_dtb_abs_cm", "elevation_m"
)

.allo_haversine_km <- function(lon1, lat1, lon2, lat2) {
  rad <- pi / 180.0
  dl <- outer(lat1 * rad, lat2 * rad, "-")
  dn <- outer(lon1 * rad, lon2 * rad, "-")
  a <- sin(dl / 2.0)^2 + outer(cos(lat1 * rad), cos(lat2 * rad), "*") * sin(dn / 2.0)^2
  a_cl <- pmin(sqrt(pmax(a, 0.0)), 1.0)
  matrix(6371.0088 * 2.0 * asin(as.numeric(a_cl)), nrow = length(lon1), ncol = length(lon2))
}

.allo_zahn_bfs_weights <- function(start_node, drop_e, mu, mv, mw, max_depth = 2L) {
  n_e <- length(mu)
  q_n <- c(start_node); q_d <- c(0L); vis <- c(start_node)
  used <- rep(FALSE, n_e); used[drop_e] <- TRUE
  w_loc <- numeric(0); hd <- 1L
  while (hd <= length(q_n)) {
    cur <- q_n[hd]; dep <- q_d[hd]; hd <- hd + 1L
    if (dep >= max_depth) next
    inc <- which(!used & (mu == cur | mv == cur))
    for (ei in inc) {
      used[ei] <- TRUE; w_loc <- c(w_loc, mw[ei])
      nxt <- if (mu[ei] == cur) mv[ei] else mu[ei]
      if (!(nxt %in% vis)) { vis <- c(vis, nxt); q_n <- c(q_n, nxt); q_d <- c(q_d, dep + 1L) }
    }
  }
  w_loc
}

.allo_compute_zahn_from_pair <- function(coords_a, coords_b, zahn_k = 2.0, min_ratio = 2.5, zahn_depth = 2L) {
  na <- nrow(coords_a); nb <- nrow(coords_b); ng <- na + nb
  if (na < 3L || nb < 3L) return(list(g_km = NA_real_, zahn_ratio = NA_real_, zahn_ok = FALSE, i_a = 1L, i_b = 1L))
  xy <- rbind(coords_a, coords_b)
  D <- .allo_haversine_km(xy[, 1L], xy[, 2L], xy[, 1L], xy[, 2L])
  D_ab <- D[seq_len(na), (na + 1L):ng, drop = FALSE]
  pos_ab <- which.min(D_ab)
  i_a <- ((pos_ab - 1L) %% na) + 1L
  i_b <- ((pos_ab - 1L) %/% na) + 1L
  g_km <- as.numeric(D_ab[i_a, i_b])

  # Build exact Prim MST on pooled coordinates to evaluate Zahn (1971) bridge edge
  diag(D) <- Inf
  in_t <- logical(ng); in_t[1L] <- TRUE
  mu <- integer(ng - 1L); mv <- integer(ng - 1L); mw <- numeric(ng - 1L)
  bd <- D[1L, ]; bp <- rep(1L, ng)
  for (ei in seq_len(ng - 1L)) {
    cd <- which(!in_t); pk <- cd[which.min(bd[cd])[1L]]
    mu[ei] <- bp[pk]; mv[ei] <- pk; mw[ei] <- bd[pk]; in_t[pk] <- TRUE
    rm_i <- which(!in_t)
    if (length(rm_i) > 0L) {
      im <- rm_i[D[pk, rm_i] < bd[rm_i]]
      if (length(im) > 0L) { bd[im] <- D[pk, im]; bp[im] <- pk }
    }
  }
  is_cross <- (mu <= na & mv > na) | (mu > na & mv <= na)
  cross_idx <- which(is_cross)
  if (length(cross_idx) == 0L) return(list(g_km = g_km, zahn_ratio = 0.0, zahn_ok = FALSE, i_a = i_a, i_b = i_b))
  best_e <- cross_idx[which.min(mw[cross_idx])[1L]]
  e_km <- as.numeric(mw[best_e])
  ew_u <- .allo_zahn_bfs_weights(mu[best_e], best_e, mu, mv, mw, max_depth = as.integer(zahn_depth))
  ew_v <- .allo_zahn_bfs_weights(mv[best_e], best_e, mu, mv, mw, max_depth = as.integer(zahn_depth))
  g_med <- stats::median(mw[-best_e], na.rm = TRUE)
  g_sd <- stats::sd(mw[-best_e], na.rm = TRUE); if (!is.finite(g_sd)) g_sd <- 0.0
  mu_u <- if (length(ew_u) >= 2L) mean(ew_u) else if (length(ew_u) == 1L) ew_u[1L] else g_med
  sd_u <- if (length(ew_u) >= 2L) stats::sd(ew_u) else g_sd
  mu_v <- if (length(ew_v) >= 2L) mean(ew_v) else if (length(ew_v) == 1L) ew_v[1L] else g_med
  sd_v <- if (length(ew_v) >= 2L) stats::sd(ew_v) else g_sd
  if (!is.finite(sd_u)) sd_u <- 0.0
  if (!is.finite(sd_v)) sd_v <- 0.0
  z_rat <- e_km / max(mu_u, mu_v, 5.0)
  z_ok <- is.finite(e_km) && (e_km >= 15.0) &&
    (e_km > mu_u + zahn_k * sd_u) && (e_km > mu_v + zahn_k * sd_v) && (z_rat >= min_ratio)
  list(g_km = g_km, zahn_ratio = z_rat, zahn_ok = isTRUE(z_ok), i_a = i_a, i_b = i_b)
}

load_congeneric_target_group_vouchers_r <- function(db_path = "", demo = FALSE) {
  if (isTRUE(demo) || !requireNamespace("DBI", quietly = TRUE) || !requireNamespace("RSQLite", quietly = TRUE)) return(NULL)
  cand_db <- trimws(as.character(db_path)[1L])
  if (!nzchar(cand_db)) {
    cand_db <- trimws(Sys.getenv("PLANTMATICS_DB_PATH", unset = Sys.getenv("PLANTMATICS_DB_PATH", unset = "")))
  }
  if (!nzchar(cand_db) && file.exists("data/plantmatics.sqlite")) cand_db <- "data/plantmatics.sqlite"
  if (!nzchar(cand_db) || cand_db == ":memory:" || !file.exists(cand_db)) return(NULL)
  norm_p <- normalizePath(cand_db, winslash = "/", mustWork = FALSE)
  fi <- file.info(norm_p)
  sig <- paste0(norm_p, "|", as.character(fi$mtime), "|", as.character(fi$size))
  mc <- get(".allopatry_tg_mem_cache", envir = .GlobalEnv, inherits = FALSE)
  hit <- get0(norm_p, envir = mc, inherits = FALSE)
  if (!is.null(hit) && identical(hit$sig, sig)) return(hit$df)

  con <- tryCatch(DBI::dbConnect(RSQLite::SQLite(), norm_p, flags = RSQLite::SQLITE_RO, synchronous = NULL), error = function(e) NULL)
  if (is.null(con)) return(NULL)
  on.exit(tryCatch(DBI::dbDisconnect(con), error = function(e) NULL), add = TRUE)
  if (!isTRUE(tryCatch(DBI::dbExistsTable(con, "vouchers"), error = function(e) FALSE))) return(NULL)
  cols <- tryCatch(DBI::dbListFields(con, "vouchers"), error = function(e) character(0))
  if (!all(c("decimalLatitude", "decimalLongitude", "species_standardized") %in% cols)) return(NULL)
  has_c <- "is_centroid_or_inst_coord" %in% cols
  has_u <- "coordinateUncertainty" %in% cols
  q_sql <- paste0(
    "SELECT species_standardized, decimalLongitude AS longitude, decimalLatitude AS latitude",
    if (has_c) ", is_centroid_or_inst_coord" else "",
    if (has_u) ", coordinateUncertainty" else "",
    " FROM vouchers WHERE decimalLatitude IS NOT NULL AND decimalLongitude IS NOT NULL"
  )
  df <- tryCatch(DBI::dbGetQuery(con, q_sql), error = function(e) NULL)
  if (!is.data.frame(df) || nrow(df) < 10L) return(NULL)
  la <- suppressWarnings(as.numeric(df$latitude)); lo <- suppressWarnings(as.numeric(df$longitude))
  ok <- is.finite(la) & is.finite(lo) & !(abs(la) < 1e-4 & abs(lo) < 1e-4)
  if (has_c) {
    cf <- tolower(trimws(as.character(df$is_centroid_or_inst_coord)))
    ok <- ok & !(cf %in% c("1", "1.0", "true", "t", "yes"))
  }
  if (has_u) {
    uv <- suppressWarnings(as.numeric(df$coordinateUncertainty))
    ok <- ok & (is.na(uv) | !is.finite(uv) | uv <= 15000.0)
  }
  out <- data.frame(
    species_standardized = trimws(as.character(df$species_standardized[ok])),
    longitude = lo[ok], latitude = la[ok], stringsAsFactors = FALSE
  )
  assign(norm_p, list(sig = sig, df = out), envir = mc)
  out
}

.allo_corridor_mask <- function(pts_lon, pts_lat, coords_a, coords_b, p_a, p_b, g_km) {
  n_p <- length(pts_lon)
  if (n_p == 0L || !is.finite(g_km) || g_km <= 1e-3) return(logical(n_p))
  lat0 <- 0.5 * (p_a[2L] + p_b[2L])
  km_lat <- 111.132; km_lon <- 111.320 * max(0.15, cos(lat0 * pi / 180.0))
  bx <- (p_b[1L] - p_a[1L]) * km_lon; by <- (p_b[2L] - p_a[2L]) * km_lat
  blen <- sqrt(bx^2 + by^2)
  if (!is.finite(blen) || blen <= 1e-3) return(logical(n_p))
  ux <- bx / blen; uy <- by / blen; vx <- -uy; vy <- ux
  qx <- (pts_lon - p_a[1L]) * km_lon; qy <- (pts_lat - p_a[2L]) * km_lat
  s_proj <- qx * ux + qy * uy
  t_perp <- abs(qx * vx + qy * vy)
  half_w <- max(35.0, min(250.0, 0.50 * g_km))
  cand <- which(is.finite(s_proj) & is.finite(t_perp) & s_proj >= (0.15 * blen) & s_proj <= (0.85 * blen) & t_perp <= half_w)
  out <- rep(FALSE, n_p)
  if (length(cand) == 0L) return(out)
  # Ensure corridor points stay strictly clear of both occupied sectors
  ax <- (coords_a[, 1L] - p_a[1L]) * km_lon; ay <- (coords_a[, 2L] - p_a[2L]) * km_lat
  bx_a <- (coords_b[, 1L] - p_a[1L]) * km_lon; by_a <- (coords_b[, 2L] - p_a[2L]) * km_lat
  clr <- 0.15 * blen
  for (ci in cand) {
    da <- min(sqrt((qx[ci] - ax)^2 + (qy[ci] - ay)^2))
    db <- min(sqrt((qx[ci] - bx_a)^2 + (qy[ci] - by_a)^2))
    if (is.finite(da) && is.finite(db) && da > clr && db > clr) out[ci] <- TRUE
  }
  out
}

.allo_eval_suitability_trough <- function(env_a, env_b, bg_coords, bg_env, coords_a, coords_b, p_a, p_b, g_km) {
  na_res <- list(trough_available = FALSE, trough_p = NA_real_, corr_med_suit = NA_real_, occ_q10_suit = NA_real_, trough_ok = FALSE, n_corr_bg = 0L)
  if (is.null(env_a) || is.null(env_b) || is.null(bg_coords) || is.null(bg_env)) return(na_res)
  ea <- as.data.frame(env_a, stringsAsFactors = FALSE); eb <- as.data.frame(env_b, stringsAsFactors = FALSE)
  be <- as.data.frame(bg_env, stringsAsFactors = FALSE)
  if (nrow(ea) < 3L || nrow(eb) < 3L || nrow(be) < 10L) return(na_res)
  if ("dtb_abs_cm_250m" %in% names(ea) && !("log_dtb_abs_cm" %in% names(ea))) ea$log_dtb_abs_cm <- log1p(pmax(0.0, suppressWarnings(as.numeric(ea$dtb_abs_cm_250m))))
  if ("dtb_abs_cm_250m" %in% names(eb) && !("log_dtb_abs_cm" %in% names(eb))) eb$log_dtb_abs_cm <- log1p(pmax(0.0, suppressWarnings(as.numeric(eb$dtb_abs_cm_250m))))
  if ("dtb_abs_cm_250m" %in% names(be) && !("log_dtb_abs_cm" %in% names(be))) be$log_dtb_abs_cm <- log1p(pmax(0.0, suppressWarnings(as.numeric(be$dtb_abs_cm_250m))))

  shared <- intersect(ALLOPATRY_SUITABILITY_COLS, intersect(names(ea), intersect(names(eb), names(be))))
  if (length(shared) < 2L) shared <- intersect(names(ea), intersect(names(eb), names(be)))
  if (length(shared) < 2L) return(na_res)

  c_mask <- .allo_corridor_mask(as.numeric(bg_coords[, 1L]), as.numeric(bg_coords[, 2L]), coords_a, coords_b, p_a, p_b, g_km)
  corr_i <- which(c_mask)
  if (length(corr_i) < 5L) return(na_res)

  occ_df <- rbind(ea[, shared, drop = FALSE], eb[, shared, drop = FALSE])
  keep <- vapply(shared, function(cc) {
    vo <- suppressWarnings(as.numeric(occ_df[[cc]])); vb <- suppressWarnings(as.numeric(be[[cc]][corr_i]))
    mean(is.finite(vo)) >= 0.60 && mean(is.finite(vb)) >= 0.50 && isTRUE(stats::sd(vo, na.rm = TRUE) > 1e-6)
  }, logical(1L))
  use_c <- shared[keep]
  if (length(use_c) < 2L) return(na_res)
  p <- length(use_c)

  to_mat <- function(d_in, meds = NULL, sds = NULL) {
    M <- matrix(NA_real_, nrow = nrow(d_in), ncol = p)
    for (j in seq_len(p)) {
      v <- suppressWarnings(as.numeric(d_in[[use_c[j]]]))
      mj <- if (is.null(meds)) stats::median(v[is.finite(v)], na.rm = TRUE) else meds[j]
      sj <- if (is.null(sds)) max(1e-6, stats::sd(v[is.finite(v)], na.rm = TRUE)) else sds[j]
      v[!is.finite(v)] <- mj
      M[, j] <- (v - mj) / sj
    }
    M
  }
  occ_raw <- rbind(ea[, use_c, drop = FALSE], eb[, use_c, drop = FALSE])
  meds <- vapply(use_c, function(cc) stats::median(suppressWarnings(as.numeric(occ_raw[[cc]])), na.rm = TRUE), numeric(1L))
  sds <- vapply(use_c, function(cc) max(1e-6, stats::sd(suppressWarnings(as.numeric(occ_raw[[cc]])), na.rm = TRUE)), numeric(1L))
  Za <- to_mat(ea[, use_c, drop = FALSE], meds, sds)
  Zb <- to_mat(eb[, use_c, drop = FALSE], meds, sds)
  Zc <- to_mat(be[corr_i, use_c, drop = FALSE], meds, sds)
  mu_a <- colMeans(Za); mu_b <- colMeans(Zb)
  Sa <- if (nrow(Za) >= 3L) stats::cov(Za) else diag(1.0, p)
  Sb <- if (nrow(Zb) >= 3L) stats::cov(Zb) else diag(1.0, p)
  Sw <- ((nrow(Za) - 1.0) * Sa + (nrow(Zb) - 1.0) * Sb) / max(1.0, nrow(Za) + nrow(Zb) - 2.0)
  Sw[!is.finite(Sw)] <- 0.0; Sw <- 0.5 * (Sw + t(Sw))
  Sreg <- 0.80 * Sw + 0.20 * diag(max(mean(diag(Sw), na.rm = TRUE), 0.25), p, p)
  Sinv <- tryCatch(solve(Sreg), error = function(e) diag(1.0 / pmax(diag(Sreg), 0.25), p, p))

  suit_score <- function(Z) {
    da <- sweep(Z, 2L, mu_a, "-"); db <- sweep(Z, 2L, mu_b, "-")
    d2a <- rowSums((da %*% Sinv) * da); d2b <- rowSums((db %*% Sinv) * db)
    exp(-0.5 * pmin(d2a, d2b) / p)
  }
  s_occ <- c(suit_score(Za), suit_score(Zb))
  s_cor <- suit_score(Zc)
  wt <- suppressWarnings(tryCatch(stats::wilcox.test(s_cor, s_occ, alternative = "less")$p.value, error = function(e) 1.0))
  q10_occ <- as.numeric(stats::quantile(s_occ, probs = 0.10, na.rm = TRUE, names = FALSE))
  q20_occ <- as.numeric(stats::quantile(s_occ, probs = 0.20, na.rm = TRUE, names = FALSE))
  med_c <- stats::median(s_cor, na.rm = TRUE)
  # Require corridor median suitability below lower 10th percentile (or 20th percentile at strong p < 0.01)
  t_ok <- is.finite(wt) && is.finite(med_c) && is.finite(q10_occ) &&
    ((med_c <= q10_occ && wt < 0.05) || (med_c <= q20_occ && wt < 0.01))
  list(
    trough_available = TRUE, trough_p = round(as.numeric(wt), 4),
    corr_med_suit = round(as.numeric(med_c), 4), occ_q10_suit = round(as.numeric(q10_occ), 4),
    trough_ok = isTRUE(t_ok), n_corr_bg = as.integer(length(corr_i))
  )
}

evaluate_biological_allopatry_barrier_r <- function(
  coords_a,
  coords_b,
  focal_taxon = "",
  env_a = NULL,
  env_b = NULL,
  bg_coords = NULL,
  bg_env = NULL,
  target_group_df = NULL,
  db_path = "",
  env_dir = "data/environmental",
  zahn_metrics = NULL,
  demo = FALSE
) {
  ca <- as.matrix(coords_a); cb <- as.matrix(coords_b)
  storage.mode(ca) <- "double"; storage.mode(cb) <- "double"
  ca <- ca[is.finite(ca[, 1L]) & is.finite(ca[, 2L]), , drop = FALSE]
  cb <- cb[is.finite(cb[, 1L]) & is.finite(cb[, 2L]), , drop = FALSE]
  if (nrow(ca) < 3L || nrow(cb) < 3L) {
    return(list(
      is_verified_biological_allopatry = FALSE, status = "Insufficient_Sector_Points",
      gap_km = NA_real_, zahn_ratio = NA_real_, zahn_ok = FALSE,
      target_group_n = NA_integer_, target_group_p = NA_real_, tg_ok = FALSE,
      suitability_trough_p = NA_real_, corr_med_suit = NA_real_, occ_q10_suit = NA_real_, trough_ok = FALSE
    ))
  }

  zm <- if (is.list(zahn_metrics) && !is.null(zahn_metrics$g_km) && !is.null(zahn_metrics$zahn_ok)) {
    D_ab <- .allo_haversine_km(ca[, 1L], ca[, 2L], cb[, 1L], cb[, 2L])
    pos <- which.min(D_ab)
    list(g_km = as.numeric(zahn_metrics$g_km), zahn_ratio = as.numeric(zahn_metrics$zahn_ratio),
         zahn_ok = isTRUE(zahn_metrics$zahn_ok) && is.finite(zahn_metrics$g_km) && zahn_metrics$g_km >= 15.0,
         i_a = ((pos - 1L) %% nrow(ca)) + 1L, i_b = ((pos - 1L) %/% nrow(ca)) + 1L)
  } else {
    .allo_compute_zahn_from_pair(ca, cb)
  }
  p_a <- ca[zm$i_a, ]; p_b <- cb[zm$i_b, ]; g_km <- zm$g_km

  # Criterion 2: Congeneric Target-Group Absence Test (10 km deduplicated demes; Phillips et al. 2009)
  explicit_tg <- (!is.null(target_group_df) && is.data.frame(target_group_df)) || (nzchar(trimws(as.character(db_path)[1L])))
  tg_df <- if (!is.null(target_group_df) && is.data.frame(target_group_df)) target_group_df else load_congeneric_target_group_vouchers_r(db_path = db_path, demo = demo)
  tg_avail <- FALSE; tg_n <- NA_integer_; tg_p <- NA_real_; tg_ok <- FALSE
  if (is.data.frame(tg_df) && nrow(tg_df) >= 20L && all(c("longitude", "latitude", "species_standardized") %in% names(tg_df))) {
    lo_all <- c(ca[, 1L], cb[, 1L]); la_all <- c(ca[, 2L], cb[, 2L])
    pad_deg <- max(0.5, min(3.0, (0.25 * g_km) / 111.0))
    in_reg <- is.finite(tg_df$longitude) & is.finite(tg_df$latitude) &
      tg_df$longitude >= (min(lo_all) - pad_deg) & tg_df$longitude <= (max(lo_all) + pad_deg) &
      tg_df$latitude >= (min(la_all) - pad_deg) & tg_df$latitude <= (max(la_all) + pad_deg)
    reg_df <- tg_df[in_reg, , drop = FALSE]
    if (nrow(reg_df) >= 10L) {
      f_low <- tolower(trimws(as.character(focal_taxon)[1L]))
      sp_r <- tolower(trimws(as.character(reg_df$species_standardized)))
      is_foc_r <- if (nzchar(f_low)) (sp_r == f_low) else rep(FALSE, nrow(reg_df))
      # Guard implicit default DB fallback so synthetic test species never collide with live Packera vouchers
      focal_in_db <- explicit_tg || (sum(is_foc_r) >= 3L)
      if (focal_in_db && sum(!is_foc_r) >= 5L) {
        tg_avail <- TRUE
        dm_r <- sprintf("%d_%d", as.integer(floor(reg_df$latitude / 0.09)), as.integer(floor(reg_df$longitude / 0.11)))
        n_gen_dm <- length(unique(dm_r))
        # Use observed focal demes from coords_a + coords_b if focal_taxon absent from target_group_df
        dm_occ <- unique(sprintf("%d_%d", as.integer(floor(la_all / 0.09)), as.integer(floor(lo_all / 0.11))))
        n_foc_dm <- max(length(unique(dm_r[is_foc_r])), length(dm_occ))
        pi_foc <- min(0.85, max(0.02, as.numeric(n_foc_dm) / max(as.numeric(n_gen_dm), as.numeric(n_foc_dm) + 1.0)))

        cm_tg <- .allo_corridor_mask(reg_df$longitude, reg_df$latitude, ca, cb, p_a, p_b, g_km)
        n_foc_corr <- length(unique(dm_r[cm_tg & is_foc_r]))
        n_oth_corr <- length(unique(dm_r[cm_tg & !is_foc_r]))
        tg_n <- as.integer(n_oth_corr)
        tg_p <- if (n_foc_corr > 0L) 1.0 else round((1.0 - pi_foc)^as.numeric(n_oth_corr), 6)
        tg_ok <- (n_foc_corr == 0L) && (n_oth_corr >= 3L) && is.finite(tg_p) && (tg_p < 0.05)
      }
    }
  }

  # Criterion 3: Intervening Habitat Suitability Trough (Anderson, Gomez-Laverde & Peterson 2002)
  if ((is.null(bg_coords) || is.null(bg_env)) && !is.null(env_a) && !is.null(env_b) && !isTRUE(demo) &&
      exists("build_or_load_na_bg_quadrature_r", mode = "function")) {
    q_obj <- tryCatch(build_or_load_na_bg_quadrature_r(env_dir = env_dir, demo = FALSE), error = function(e) NULL)
    if (is.list(q_obj) && is.data.frame(q_obj$df)) {
      bc_q <- if (!is.null(q_obj$coords)) q_obj$coords else if (all(c("longitude", "latitude") %in% names(q_obj$df))) cbind(as.numeric(q_obj$df$longitude), as.numeric(q_obj$df$latitude)) else NULL
      if (!is.null(bc_q)) { bg_coords <- bc_q; bg_env <- q_obj$df }
    }
  }
  tr_res <- .allo_eval_suitability_trough(env_a, env_b, bg_coords, bg_env, ca, cb, p_a, p_b, g_km)

  # Combine criteria: require Zahn always; require TG absence whenever TG DB is available; require trough whenever BG env is available
  pass_all <- isTRUE(zm$zahn_ok) &&
    (!tg_avail || isTRUE(tg_ok)) &&
    (!tr_res$trough_available || isTRUE(tr_res$trough_ok))
  st_lbl <- if (!isTRUE(zm$zahn_ok)) {
    "Continuous_Spatial_Graph"
  } else if (tg_avail && !isTRUE(tg_ok)) {
    "Uncorroborated_Sampling_Gap"
  } else if (tr_res$trough_available && !isTRUE(tr_res$trough_ok)) {
    "Continuous_Suitable_Corridor"
  } else {
    "Verified_Biological_Allopatry"
  }

  list(
    is_verified_biological_allopatry = isTRUE(pass_all),
    status = st_lbl,
    gap_km = round(as.numeric(g_km), 2),
    zahn_ratio = round(as.numeric(zm$zahn_ratio), 3),
    zahn_ok = isTRUE(zm$zahn_ok),
    target_group_n = tg_n,
    target_group_p = tg_p,
    tg_ok = isTRUE(tg_ok),
    tg_available = isTRUE(tg_avail),
    suitability_trough_p = tr_res$trough_p,
    corr_med_suit = tr_res$corr_med_suit,
    occ_q10_suit = tr_res$occ_q10_suit,
    trough_ok = isTRUE(tr_res$trough_ok),
    trough_available = isTRUE(tr_res$trough_available)
  )
}
