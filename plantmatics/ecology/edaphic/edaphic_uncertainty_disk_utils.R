#!/usr/bin/env Rscript
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/ecology/edaphic/edaphic_uncertainty_disk_utils.R
# Project: Plantmatics Species Delimitation & Morphometrics Pipeline (NCU)
# Description:
#   Herbarium positional-uncertainty disk measurement-error integration
#   (Hefley et al. 2014; Velasquez-Tibata et al. 2016; Gabor et al. 2022),
#   SSURGO/gNATSGO area-weighted outcrop & lithic Landscape Enrichment Ratio
#   (LER), transboundary North America regolith/surficial/EPA-L4 extraction,
#   and multi-scale focal DEM Topographic Position Index (100 m vs. 1000 m).
#   Pure POSIX ERE compliant (zero Perl escapes).
# ==============================================================================

NA_SUBSTRATE_CACHE_COLS <- c(
  "ssurgo_disk_outcrop_prob", "ssurgo_disk_lithic_prob", "ssurgo_disk_hydric_prob",
  "outcrop_ler_10km", "solus_lithicdpt_q05_cm", "dtb_abs_cm_250m",
  "r_horizon_prob_250m", "sedimentary_thickness_m", "surficial_material_class",
  "macrostrat_lith_class", "macrostrat_map_scale",
  "topo_tpi_100m", "topo_tpi_1000m", "epa_l4_code"
)

compute_uncertainty_disk_ler_r <- function(pi_disk, pi_bg, eps = 1e-4) {
  pd <- suppressWarnings(as.numeric(pi_disk))
  pb <- suppressWarnings(as.numeric(pi_bg))
  n <- max(length(pd), length(pb))
  if (n == 0L) return(numeric(0))
  pd <- rep_len(pd, n); pb <- rep_len(pb, n)
  ok <- is.finite(pd) & is.finite(pb)
  out <- rep(NA_real_, n)
  if (any(ok)) {
    pdc <- pmin(1.0, pmax(0.0, pd[ok]))
    pbc <- pmin(1.0, pmax(0.0, pb[ok]))
    out[ok] <- round(log10((pdc + eps) / (pbc + eps)), 4)
  }
  out
}

compute_uncertainty_disk_precision_weights <- function(
  df,
  train_max_unc_m = 2500.0,
  passive_max_unc_m = 5000.0,
  min_disk_m = 100.0
) {
  df <- as.data.frame(df, stringsAsFactors = FALSE)
  n <- nrow(df)
  if (n == 0L) {
    return(list(
      disk_radius_m = numeric(0), is_train_eligible = logical(0),
      is_passive_eligible = logical(0), precision_weight = numeric(0)
    ))
  }
  had_unc <- !isTRUE(attr(df, "missing_unc_col")) && any(c("coordinateUncertaintyInMeters", "coordinateUncertainty") %in% names(df))
  unc <- if ("coordinateUncertaintyInMeters" %in% names(df)) suppressWarnings(as.numeric(df$coordinateUncertaintyInMeters)) else rep(NA_real_, n)
  if ("coordinateUncertainty" %in% names(df)) {
    u2 <- suppressWarnings(as.numeric(df$coordinateUncertainty))
    unc[!is.finite(unc) & is.finite(u2)] <- u2[!is.finite(unc) & is.finite(u2)]
  }
  q_c <- rep(FALSE, n)
  if ("is_centroid_or_inst_coord" %in% names(df)) {
    raw_q <- df$is_centroid_or_inst_coord
    q_c <- if (is.logical(raw_q)) (!is.na(raw_q) & raw_q) else if (is.numeric(raw_q) || is.integer(raw_q)) (!is.na(raw_q) & is.finite(raw_q) & raw_q != 0) else (tolower(trimws(as.character(raw_q))) %in% c("true", "1", "t", "yes"))
    q_c[is.na(q_c)] <- FALSE
  }
  # Zero-trust missing-uncertainty invariant: when uncertainty column exists, missing/NA rows never train
  is_tr <- if (had_unc) (!q_c & is.finite(unc) & (unc > 0.0) & (unc <= as.numeric(train_max_unc_m))) else (!q_c)
  is_pa <- if (had_unc) (!q_c & is.finite(unc) & (unc > as.numeric(train_max_unc_m)) & (unc <= as.numeric(passive_max_unc_m))) else rep(FALSE, n)
  r_disk <- ifelse(is.finite(unc) & unc > 0.0, pmin(as.numeric(train_max_unc_m), pmax(as.numeric(min_disk_m), unc)), as.numeric(min_disk_m))

  v_accum <- (r_disk / 1000.0)^2 / 4.0
  if (all(c("ph_q10_buffer", "ph_q90_buffer") %in% names(df))) {
    ph_sd <- (suppressWarnings(as.numeric(df$ph_q90_buffer)) - suppressWarnings(as.numeric(df$ph_q10_buffer))) / 2.563
    ok_ph <- is.finite(ph_sd) & ph_sd >= 0.0
    if (any(ok_ph)) v_accum[ok_ph] <- v_accum[ok_ph] + 0.5 * pmin(4.0, ph_sd[ok_ph]^2)
  }
  if (all(c("fine_bedrock_depth_cm", "solus_lithicdpt_q05_cm") %in% names(df))) {
    bd_sp <- abs(suppressWarnings(as.numeric(df$fine_bedrock_depth_cm)) - suppressWarnings(as.numeric(df$solus_lithicdpt_q05_cm))) / 100.0
    ok_bd <- is.finite(bd_sp) & bd_sp >= 0.0
    if (any(ok_bd)) v_accum[ok_bd] <- v_accum[ok_bd] + 0.25 * pmin(4.0, bd_sp[ok_bd]^2)
  }
  w_prec <- ifelse(is_tr, round(pmin(1.0, pmax(0.15, 1.0 / (1.0 + pmax(0.0, v_accum)))), 4), 0.0)
  list(
    disk_radius_m = round(r_disk, 1),
    is_train_eligible = is_tr,
    is_passive_eligible = is_pa,
    precision_weight = w_prec
  )
}

.classify_surficial_material_r <- function(raw_desc) {
  txt <- tolower(trimws(sub("[[:space:]]*\\|.*$", "", ifelse(is.na(raw_desc), "", as.character(raw_desc)))))
  n <- length(txt)
  out <- rep("Residual_Mixed_Regolith", n)
  empty_m <- !nzchar(txt) | txt %in% c("na", "nan", "none", "null", "water")
  out[empty_m] <- "Unknown_Surficial"
  m_c <- !empty_m & grepl("coastal|marine|beach|barrier|terrace.*sand|quartz.*sand|sand[[:space:]]+sheet", txt)
  m_e <- !empty_m & !m_c & grepl("loess|eolian|aeolian|windblown|dune[[:space:]]+sand", txt)
  m_a <- !empty_m & !m_c & !m_e & grepl("alluv|floodplain|fluvial|river|stream|delta", txt)
  m_g <- !empty_m & !m_c & !m_e & !m_a & grepl("glacial|proglacial|till|moraine|drift|outwash|lacustrine|glaciolacustrine|glaciofluvial", txt)
  m_o <- !empty_m & !m_c & !m_e & !m_a & !m_g & grepl("peat|muck|swamp|marsh|organic|bog|fen", txt)
  m_k <- !empty_m & !m_c & !m_e & !m_a & !m_g & !m_o & grepl("carbonate|calcareous|limestone|dolomite|karst|chalk|marl", txt)
  m_s <- !empty_m & !m_c & !m_e & !m_a & !m_g & !m_o & !m_k & grepl("igneous|metamorphic|volcanic|basaltic|rhyolitic|saprolite|crystalline|granit|piedmont|appalachian", txt)
  m_x <- !empty_m & !m_c & !m_e & !m_a & !m_g & !m_o & !m_k & !m_s & grepl("exposed[[:space:]]+bedrock|bare[[:space:]]+rock|thin.*colluv|colluvial|bedrock.*exposed|rock[[:space:]]+outcrop|talus|scree", txt)
  out[m_c] <- "Coastal_Marine_Sand"; out[m_e] <- "Eolian_Loess_Sand"; out[m_a] <- "Alluvial_Floodplain"
  out[m_g] <- "Glacial_Till_Outwash"; out[m_o] <- "Organic_Wetland_Peat"; out[m_k] <- "Carbonate_Karst_Residuum"
  out[m_s] <- "Residual_Crystalline_Saprolite"; out[m_x] <- "Exposed_Bedrock_Thin_Colluvium"
  out
}

.aggregate_disk_mupolygons_r <- function(poly_sf, comp_df, pt_5070_xy, r_disk_m) {
  if (is.null(poly_sf) || nrow(poly_sf) == 0L || is.null(comp_df) || nrow(comp_df) == 0L) {
    return(c(outcrop = NA_real_, lithic = NA_real_, hydric = NA_real_))
  }
  p5070 <- tryCatch(sf::st_transform(sf::st_make_valid(poly_sf), 5070L), error = function(e) NULL)
  if (is.null(p5070) || nrow(p5070) == 0L) return(c(outcrop = NA_real_, lithic = NA_real_, hydric = NA_real_))
  areas <- as.numeric(sf::st_area(p5070))
  cents <- tryCatch(sf::st_coordinates(suppressWarnings(sf::st_point_on_surface(p5070))), error = function(e) NULL)
  sig <- max(25.0, 0.5 * as.numeric(r_disk_m))
  k_w <- if (!is.null(cents) && nrow(cents) == nrow(p5070)) {
    d2 <- (cents[, 1L] - pt_5070_xy[1L])^2 + (cents[, 2L] - pt_5070_xy[2L])^2
    areas * exp(-0.5 * d2 / (sig * sig))
  } else areas
  k_w[!is.finite(k_w) | k_w < 0.0] <- 0.0
  tot_w <- sum(k_w)
  if (!is.finite(tot_w) || tot_w <= 0.0) return(c(outcrop = NA_real_, lithic = NA_real_, hydric = NA_real_))

  mk_col <- intersect(c("mukey", "MUKEY"), names(p5070))[1L]
  if (is.na(mk_col)) return(c(outcrop = NA_real_, lithic = NA_real_, hydric = NA_real_))
  p_mks <- as.character(p5070[[mk_col]])

  c_mk <- as.character(comp_df$mukey)
  cpct <- suppressWarnings(as.numeric(comp_df$comppct_r)); cpct[!is.finite(cpct) | cpct < 0.0] <- 0.0
  cn_lc <- tolower(trimws(ifelse(is.na(comp_df$compname), "", as.character(comp_df$compname))))
  ck_lc <- tolower(trimws(ifelse(is.na(comp_df$compkind), "", as.character(comp_df$compkind))))
  ts_lc <- tolower(trimws(ifelse(is.na(comp_df$taxsubgrp), "", as.character(comp_df$taxsubgrp))))
  hy_lc <- tolower(trimws(ifelse(is.na(comp_df$hydricrating), "", as.character(comp_df$hydricrating))))
  rd_v <- if ("min_lithic_resdept_cm" %in% names(comp_df)) suppressWarnings(as.numeric(comp_df$min_lithic_resdept_cm)) else rep(NA_real_, nrow(comp_df))

  is_ant <- grepl("(^|[^[:alnum:]_])(urban land|water|dumps|pits|quarries|udorthents|borrow|beaches)($|[^[:alnum:]_])", cn_lc) & !grepl("rock|outcrop|boulder", cn_lc)
  is_ro <- !is_ant & ((ck_lc == "miscellaneous area" & grepl("rock|rubble|outcrop|boulder", cn_lc)) | grepl("(^|[^[:alnum:]_])(rock outcrop|rock land|flatrock|glade)($|[^[:alnum:]_])", cn_lc))
  is_li <- !is_ant & !is_ro & (grepl("(^|[^[:alnum:]_])lithic($|[^[:alnum:]_])", ts_lc) | (is.finite(rd_v) & rd_v <= 50.0))
  is_hy <- !is_ant & (hy_lc == "yes")

  mu_u <- unique(p_mks)
  ro_by_mu <- stats::setNames(numeric(length(mu_u)), mu_u)
  li_by_mu <- stats::setNames(numeric(length(mu_u)), mu_u)
  hy_by_mu <- stats::setNames(numeric(length(mu_u)), mu_u)
  for (mk in mu_u) {
    ii <- which(c_mk == mk)
    if (length(ii) == 0L) next
    den <- max(100.0, sum(cpct[ii], na.rm = TRUE))
    ro_by_mu[[mk]] <- min(1.0, sum(cpct[ii][is_ro[ii]], na.rm = TRUE) / den)
    li_by_mu[[mk]] <- min(1.0, sum(cpct[ii][is_li[ii]], na.rm = TRUE) / den)
    hy_by_mu[[mk]] <- min(1.0, sum(cpct[ii][is_hy[ii]], na.rm = TRUE) / den)
  }
  c(
    outcrop = round(sum(k_w * ro_by_mu[p_mks], na.rm = TRUE) / tot_w, 4),
    lithic = round(sum(k_w * li_by_mu[p_mks], na.rm = TRUE) / tot_w, 4),
    hydric = round(sum(k_w * hy_by_mu[p_mks], na.rm = TRUE) / tot_w, 4)
  )
}

extract_ssurgo_uncertainty_disk_probs <- function(
  df,
  max_radius_m = 2500.0,
  bg_radius_m = 10000.0,
  demo = FALSE,
  allow_live_sda = TRUE,
  sda_spatial_fn = NULL,
  sda_query_fn = NULL
) {
  df <- as.data.frame(df, stringsAsFactors = FALSE)
  n <- nrow(df)
  if (n == 0L) return(df)
  for (cc in c("ssurgo_disk_outcrop_prob", "ssurgo_disk_lithic_prob", "ssurgo_disk_hydric_prob", "outcrop_ler_10km")) {
    if (!(cc %in% names(df))) df[[cc]] <- rep(NA_real_, n)
  }

  lat_v <- suppressWarnings(as.numeric(if ("latitude" %in% names(df)) df$latitude else if ("decimalLatitude" %in% names(df)) df$decimalLatitude else rep(NA_real_, n)))
  lon_v <- suppressWarnings(as.numeric(if ("longitude" %in% names(df)) df$longitude else if ("decimalLongitude" %in% names(df)) df$decimalLongitude else rep(NA_real_, n)))
  in_conus <- is.finite(lat_v) & is.finite(lon_v) & lat_v >= 24.5 & lat_v <= 49.5 & lon_v >= -125.0 & lon_v <= -66.5
  pw <- compute_uncertainty_disk_precision_weights(df, train_max_unc_m = max_radius_m)

  need_q <- in_conus & (pw$is_train_eligible | pw$is_passive_eligible) & (!is.finite(suppressWarnings(as.numeric(df$ssurgo_disk_outcrop_prob))) | !is.finite(suppressWarnings(as.numeric(df$ssurgo_disk_hydric_prob))) | !is.finite(suppressWarnings(as.numeric(df$outcrop_ler_10km))))
  can_sda <- !isTRUE(demo) && isTRUE(allow_live_sda) && any(need_q) && requireNamespace("sf", quietly = TRUE) &&
    ((!is.null(sda_spatial_fn) && !is.null(sda_query_fn)) || requireNamespace("soilDB", quietly = TRUE))

  if (can_sda) {
    sp_fn <- if (!is.null(sda_spatial_fn)) sda_spatial_fn else soilDB::SDA_spatialQuery
    sq_fn <- if (!is.null(sda_query_fn)) sda_query_fn else soilDB::SDA_query
    idx_q <- which(need_q)
    # Deduplicate by (lat_lon_key, quantized radius) to avoid redundant SDA requests
    r_q <- round(pw$disk_radius_m[idx_q] / 25.0) * 25.0
    uk <- sprintf("%.5f_%.5f_%.0f", lat_v[idx_q], lon_v[idx_q], r_q)
    u_first <- which(!duplicated(uk))
    u_map <- match(uk, uk[u_first])
    sf::sf_use_s2(FALSE)
    res_mat <- matrix(NA_real_, nrow = length(u_first), ncol = 4L)
    query_one_disk <- function(ui) {
      ii <- idx_q[u_first[ui]]
      ri <- pw$disk_radius_m[ii]
      sf::sf_use_s2(FALSE)
      pt_wgs <- sf::st_sfc(sf::st_point(c(lon_v[ii], lat_v[ii])), crs = 4326L)
      pt_5070 <- sf::st_transform(pt_wgs, 5070L)
      xy_5070 <- as.numeric(sf::st_coordinates(pt_5070)[1L, 1:2])
      disk_wgs <- sf::st_transform(sf::st_buffer(pt_5070, dist = ri), 4326L)
      poly_d <- tryCatch(sp_fn(geom = sf::st_sf(gid = 1L, geometry = disk_wgs), what = "mupolygon", geomIntersection = TRUE), error = function(e) NULL)
      if (is.null(poly_d) || nrow(poly_d) == 0L) return(rep(NA_real_, 4L))
      mk_col <- intersect(c("mukey", "MUKEY"), names(poly_d))[1L]
      if (is.na(mk_col)) return(rep(NA_real_, 4L))
      mks <- unique(as.character(poly_d[[mk_col]]))
      mks <- mks[!is.na(mks) & nzchar(mks)]
      if (length(mks) == 0L) return(rep(NA_real_, 4L))
      mk_in <- paste(sprintf("'%s'", gsub("[^0-9A-Za-z_-]", "", mks)), collapse = ", ")
      q_sql <- paste0(
        "SELECT c.mukey, c.cokey, c.compname, c.compkind, c.comppct_r, c.taxsubgrp, c.hydricrating, ",
        "MIN(CASE WHEN LOWER(ISNULL(cr.reskind, '')) LIKE '%lithic%' OR LOWER(ISNULL(cr.reskind, '')) LIKE '%bedrock%' THEN cr.resdept_r ELSE NULL END) AS min_lithic_resdept_cm ",
        "FROM component c LEFT JOIN corestrictions cr ON c.cokey = cr.cokey ",
        "WHERE c.mukey IN (", mk_in, ") ",
        "GROUP BY c.mukey, c.cokey, c.compname, c.compkind, c.comppct_r, c.taxsubgrp, c.hydricrating"
      )
      comp_d <- tryCatch(sq_fn(q_sql), error = function(e) NULL)
      if (is.null(comp_d) || nrow(comp_d) == 0L) return(rep(NA_real_, 4L))
      ag <- .aggregate_disk_mupolygons_r(poly_d, comp_d, xy_5070, ri)
      pi_az <- max(ag[["outcrop"]], 0.5 * ag[["lithic"]], na.rm = TRUE)
      if (!is.finite(pi_az)) pi_az <- 0.0
      pi_bg <- 0.005
      if (is.null(sda_spatial_fn) && requireNamespace("soilDB", quietly = TRUE) && requireNamespace("terra", quietly = TRUE)) {
        bg_b <- sf::st_bbox(sf::st_transform(sf::st_buffer(pt_5070, dist = min(as.numeric(bg_radius_m), 5000.0)), 4326L))
        r_mk <- tryCatch(soilDB::mukey.wcs(aoi = list(aoi = as.numeric(bg_b), crs = "EPSG:4326"), db = "gNATSGO", res = 90L), error = function(e) NULL)
        if (!is.null(r_mk)) {
          mv <- as.character(stats::na.omit(as.vector(terra::values(r_mk))))
          if (length(mv) >= 20L) {
            ro_mks <- unique(as.character(comp_d$mukey[grepl("rock outcrop|rock land|flatrock|glade", tolower(as.character(comp_d$compname)))]))
            pi_bg <- max(0.001, mean(mv %in% ro_mks))
          }
        }
      }
      c(ag[["outcrop"]], ag[["lithic"]], ag[["hydric"]], compute_uncertainty_disk_ler_r(pi_az, pi_bg))
    }
    nw_sda <- if (is.null(sda_spatial_fn) && length(u_first) >= 4L && exists("resolve_plantmatics_workers", mode = "function")) min(6L, resolve_plantmatics_workers(6L, length(u_first))) else 1L
    res_list <- if (nw_sda > 1L) {
      cl <- tryCatch(parallel::makePSOCKcluster(nw_sda), error = function(e) NULL)
      if (!is.null(cl)) {
        on.exit(tryCatch(parallel::stopCluster(cl), error = function(e) NULL), add = TRUE)
        parallel::clusterExport(cl, varlist = c("idx_q", "u_first", "pw", "lon_v", "lat_v", "sp_fn", "sq_fn", "sda_spatial_fn", "bg_radius_m", ".aggregate_disk_mupolygons_r", "compute_uncertainty_disk_ler_r"), envir = environment())
        parallel::parLapplyLB(cl, seq_along(u_first), query_one_disk)
      } else lapply(seq_along(u_first), query_one_disk)
    } else lapply(seq_along(u_first), query_one_disk)
    for (ui in seq_along(u_first)) if (is.numeric(res_list[[ui]]) && length(res_list[[ui]]) == 4L) res_mat[ui, ] <- res_list[[ui]]
    for (k in seq_along(idx_q)) {
      ii <- idx_q[k]; ui <- u_map[k]
      if (is.finite(res_mat[ui, 1L])) df$ssurgo_disk_outcrop_prob[ii] <- res_mat[ui, 1L]
      if (is.finite(res_mat[ui, 2L])) df$ssurgo_disk_lithic_prob[ii] <- res_mat[ui, 2L]
      if (is.finite(res_mat[ui, 3L])) df$ssurgo_disk_hydric_prob[ii] <- res_mat[ui, 3L]
      if (is.finite(res_mat[ui, 4L])) df$outcrop_ler_10km[ii] <- res_mat[ui, 4L]
    }
  }

  # Deterministic fallback from cached point SSURGO percentages when offline or already populated
  ro_p <- if ("ssurgo_rock_outcrop_pct" %in% names(df)) suppressWarnings(as.numeric(df$ssurgo_rock_outcrop_pct)) / 100.0 else rep(NA_real_, n)
  li_p <- if ("ssurgo_lithic_series_pct" %in% names(df)) suppressWarnings(as.numeric(df$ssurgo_lithic_series_pct)) / 100.0 else rep(NA_real_, n)
  m_ro <- !is.finite(suppressWarnings(as.numeric(df$ssurgo_disk_outcrop_prob))) & is.finite(ro_p)
  if (any(m_ro)) df$ssurgo_disk_outcrop_prob[m_ro] <- round(pmin(1.0, pmax(0.0, ro_p[m_ro])), 4)
  m_li <- !is.finite(suppressWarnings(as.numeric(df$ssurgo_disk_lithic_prob))) & is.finite(li_p)
  if (any(m_li)) df$ssurgo_disk_lithic_prob[m_li] <- round(pmin(1.0, pmax(0.0, li_p[m_li])), 4)
  m_ler <- !is.finite(suppressWarnings(as.numeric(df$outcrop_ler_10km))) & (is.finite(df$ssurgo_disk_outcrop_prob) | is.finite(df$ssurgo_disk_lithic_prob))
  if (any(m_ler)) {
    p_az <- pmax(ifelse(is.finite(df$ssurgo_disk_outcrop_prob), df$ssurgo_disk_outcrop_prob, 0.0), 0.5 * ifelse(is.finite(df$ssurgo_disk_lithic_prob), df$ssurgo_disk_lithic_prob, 0.0))
    df$outcrop_ler_10km[m_ler] <- compute_uncertainty_disk_ler_r(p_az[m_ler], rep(0.005, sum(m_ler)))
  }
  df
}

extract_transboundary_na_substrate_layers <- function(df, env_dir = "data/environmental", demo = FALSE) {
  df <- as.data.frame(df, stringsAsFactors = FALSE)
  n <- nrow(df)
  if (n == 0L) return(df)
  for (nc in c("solus_lithicdpt_q05_cm", "dtb_abs_cm_250m", "r_horizon_prob_250m", "sedimentary_thickness_m")) {
    if (!(nc %in% names(df))) df[[nc]] <- rep(NA_real_, n)
  }
  for (tc in c("surficial_material_class", "macrostrat_lith_class", "macrostrat_map_scale", "epa_l4_code")) {
    if (!(tc %in% names(df))) df[[tc]] <- rep(NA_character_, n)
  }
  lat_v <- suppressWarnings(as.numeric(if ("latitude" %in% names(df)) df$latitude else if ("decimalLatitude" %in% names(df)) df$decimalLatitude else rep(NA_real_, n)))
  lon_v <- suppressWarnings(as.numeric(if ("longitude" %in% names(df)) df$longitude else if ("decimalLongitude" %in% names(df)) df$decimalLongitude else rep(NA_real_, n)))
  v_idx <- which(is.finite(lat_v) & is.finite(lon_v))
  if (isTRUE(demo) || length(v_idx) == 0L) return(df)

  lon_c <- lon_v[v_idx]; lat_c <- lat_v[v_idx]
  if (requireNamespace("terra", quietly = TRUE)) {
    r_specs <- list(
      list(col = "solus_lithicdpt_q05_cm", path = file.path(env_dir, "solus_100m", "anylithicdpt_cm_l.tif"), scale = 1.0, lo = 0.0, hi = 200.0),
      list(col = "dtb_abs_cm_250m", path = file.path(env_dir, "regolith_na", "BDTICM_M_250m_NA.tif"), scale = 1.0, lo = 0.0, hi = 50000.0),
      list(col = "r_horizon_prob_250m", path = file.path(env_dir, "regolith_na", "BDRLOG_M_250m_NA.tif"), scale = 1.0, lo = 0.0, hi = 100.0)
    )
    pel_tifs <- if (dir.exists(file.path(env_dir, "pelletier_regolith"))) list.files(file.path(env_dir, "pelletier_regolith"), pattern = "sedimentary.*\\.(tif|tiff)$", full.names = TRUE, ignore.case = TRUE) else character(0)
    if (length(pel_tifs) > 0L) r_specs[[length(r_specs) + 1L]] <- list(col = "sedimentary_thickness_m", path = pel_tifs[1L], scale = 1.0, lo = 0.0, hi = 500.0)
    r_specs <- Filter(function(sp) file.exists(sp$path) && any(!is.finite(suppressWarnings(as.numeric(df[[sp$col]][v_idx])))), r_specs)
    if (length(r_specs) > 0L) {
      ext_one <- function(sp) tryCatch({
        r <- terra::rast(sp$path)
        pv <- terra::vect(data.frame(longitude = lon_c, latitude = lat_c), geom = c("longitude", "latitude"), crs = "EPSG:4326")
        if (!isTRUE(tryCatch(terra::same.crs(pv, r), error = function(e) FALSE))) pv <- terra::project(pv, terra::crs(r))
        vv <- suppressWarnings(as.numeric(terra::extract(r, pv)[[2L]])) * sp$scale
        vv[!is.finite(vv) | vv < sp$lo | vv > sp$hi] <- NA_real_
        list(col = sp$col, vals = round(vv, 2))
      }, error = function(e) list(col = sp$col, vals = rep(NA_real_, length(v_idx))))
      nw <- if (length(r_specs) >= 2L && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(4L, length(r_specs)) else 1L
      if (nw > 1L) gc(FALSE)
      outs <- if (nw > 1L && exists("plantmatics_par_lapply", mode = "function")) plantmatics_par_lapply(r_specs, ext_one, mc.cores = nw, mc.preschedule = FALSE) else lapply(r_specs, ext_one)
      for (o in outs) {
        miss <- !is.finite(suppressWarnings(as.numeric(df[[o$col]][v_idx]))) & is.finite(o$vals)
        if (any(miss)) df[[o$col]][v_idx[miss]] <- o$vals[miss]
      }
    }
    miss_sed <- !is.finite(suppressWarnings(as.numeric(df$sedimentary_thickness_m))) & is.finite(suppressWarnings(as.numeric(df$dtb_abs_cm_250m)))
    if (any(miss_sed)) df$sedimentary_thickness_m[miss_sed] <- round(as.numeric(df$dtb_abs_cm_250m[miss_sed]) / 100.0, 2)
  }

  if (requireNamespace("sf", quietly = TRUE)) {
    sf::sf_use_s2(FALSE)
    if (!exists(".na_sub_sf_cache", envir = .GlobalEnv, inherits = FALSE)) assign(".na_sub_sf_cache", new.env(hash = TRUE, parent = emptyenv()), envir = .GlobalEnv)
    ce <- get(".na_sub_sf_cache", envir = .GlobalEnv, inherits = FALSE)
    pts_sf <- sf::st_as_sf(data.frame(longitude = lon_c, latitude = lat_c), coords = c("longitude", "latitude"), crs = 4326L)

    ds_p <- file.path(env_dir, "surficial_ds425", "ds425_conus_surficial.gpkg")
    if (file.exists(ds_p) && any(is.na(df$surficial_material_class[v_idx]) | !nzchar(trimws(as.character(df$surficial_material_class[v_idx]))))) {
      tryCatch({
        dk <- normalizePath(ds_p, winslash = "/", mustWork = FALSE)
        sf_ds <- get0(dk, envir = ce, inherits = FALSE)
        if (is.null(sf_ds)) { sf_ds <- sf::st_read(ds_p, quiet = TRUE); assign(dk, sf_ds, envir = ce) }
        ix <- suppressMessages(sf::st_intersects(sf::st_transform(pts_sf, sf::st_crs(sf_ds)), sf_ds))
        hit <- vapply(ix, function(z) if (length(z) > 0L) z[1L] else NA_integer_, integer(1))
        dcol <- intersect(c("surficial_desc", "UNIT_NAME", "DESCRIPT"), names(sf_ds))[1L]
        if (!is.na(dcol)) {
          cls <- ifelse(is.na(hit), NA_character_, .classify_surficial_material_r(sf_ds[[dcol]][hit]))
          miss <- (is.na(df$surficial_material_class[v_idx]) | !nzchar(trimws(as.character(df$surficial_material_class[v_idx])))) & !is.na(cls)
          if (any(miss)) df$surficial_material_class[v_idx[miss]] <- cls[miss]
        }
      }, error = function(e) NULL)
    }

    e4_p <- file.path(env_dir, "epa_ecoregions_l4", "us_eco_l4.gpkg")
    if (file.exists(e4_p) && any(is.na(df$epa_l4_code[v_idx]) | !nzchar(trimws(as.character(df$epa_l4_code[v_idx]))))) {
      tryCatch({
        ek <- normalizePath(e4_p, winslash = "/", mustWork = FALSE)
        sf_e4 <- get0(ek, envir = ce, inherits = FALSE)
        if (is.null(sf_e4)) { sf_e4 <- sf::st_read(e4_p, quiet = TRUE); assign(ek, sf_e4, envir = ce) }
        ix <- suppressMessages(sf::st_intersects(sf::st_transform(pts_sf, sf::st_crs(sf_e4)), sf_e4))
        hit <- vapply(ix, function(z) if (length(z) > 0L) z[1L] else NA_integer_, integer(1))
        ccol <- intersect(c("epa_l4_code", "US_L4CODE"), names(sf_e4))[1L]
        if (!is.na(ccol)) {
          cds <- ifelse(is.na(hit), NA_character_, trimws(as.character(sf_e4[[ccol]][hit])))
          miss <- (is.na(df$epa_l4_code[v_idx]) | !nzchar(trimws(as.character(df$epa_l4_code[v_idx])))) & !is.na(cds) & nzchar(cds)
          if (any(miss)) df$epa_l4_code[v_idx[miss]] <- cds[miss]
        }
      }, error = function(e) NULL)
    }
  }
  df
}

extract_multiscale_dem_tpi <- function(df, env_dir = "data/environmental", demo = FALSE) {
  df <- as.data.frame(df, stringsAsFactors = FALSE)
  n <- nrow(df)
  if (n == 0L) return(df)
  for (cc in c("topo_tpi_100m", "topo_tpi_1000m")) if (!(cc %in% names(df))) df[[cc]] <- rep(NA_real_, n)
  lat_v <- suppressWarnings(as.numeric(if ("latitude" %in% names(df)) df$latitude else if ("decimalLatitude" %in% names(df)) df$decimalLatitude else rep(NA_real_, n)))
  lon_v <- suppressWarnings(as.numeric(if ("longitude" %in% names(df)) df$longitude else if ("decimalLongitude" %in% names(df)) df$decimalLongitude else rep(NA_real_, n)))
  need <- is.finite(lat_v) & is.finite(lon_v) & (!is.finite(suppressWarnings(as.numeric(df$topo_tpi_100m))) | !is.finite(suppressWarnings(as.numeric(df$topo_tpi_1000m))))
  if (isTRUE(demo) || !any(need) || !requireNamespace("terra", quietly = TRUE)) return(df)

  dem_dir <- file.path(env_dir, "dem_3dep_30m")
  if (!dir.exists(dem_dir)) return(df)
  dem_files <- list.files(dem_dir, pattern = "\\.(tif|tiff|hgt)$", full.names = TRUE, ignore.case = TRUE)
  dem_files <- dem_files[!grepl("^dem_3dep_regional\\.tif$", basename(dem_files), ignore.case = TRUE)]
  if (length(dem_files) == 0L) return(df)

  v_idx <- which(need)
  stems <- toupper(sub("\\.(tif|tiff|hgt)$", "", basename(dem_files), ignore.case = TRUE))
  is_grid <- grepl("^[NS][0-9]{2}[EW][0-9]{3}$", stems)
  if (!any(is_grid)) return(df)
  tmap <- stats::setNames(dem_files[is_grid], stems[is_grid])
  pt_t <- sprintf("%s%02d%s%03d", ifelse(floor(lat_v[v_idx]) >= 0, "N", "S"), abs(as.integer(floor(lat_v[v_idx]))), ifelse(floor(lon_v[v_idx]) >= 0, "E", "W"), abs(as.integer(floor(lon_v[v_idx]))))
  matched <- sort(intersect(unique(pt_t), names(tmap)))
  if (length(matched) == 0L) return(df)

  run_tile_tpi <- function(tid) {
    rs_t <- v_idx[pt_t == tid]
    lo_t <- lon_v[rs_t]; la_t <- lat_v[rs_t]
    tryCatch({
      r <- terra::rast(tmap[[tid]])
      pts <- terra::vect(data.frame(longitude = lo_t, latitude = la_t), geom = c("longitude", "latitude"), crs = "EPSG:4326")
      ep <- terra::ext(pts)
      rs <- terra::crop(r, terra::ext(ep[1L] - 0.025, ep[2L] + 0.025, ep[3L] - 0.025, ep[4L] + 0.025))
      e_pt <- suppressWarnings(as.numeric(terra::extract(rs, pts)[[2L]]))
      b100 <- terra::buffer(pts, width = 100.0)
      b1000 <- terra::buffer(pts, width = 1000.0)
      m100 <- suppressWarnings(as.numeric(terra::extract(rs, b100, fun = mean, na.rm = TRUE)[[2L]]))
      m1000 <- suppressWarnings(as.numeric(terra::extract(rs, b1000, fun = mean, na.rm = TRUE)[[2L]]))
      list(rows = rs_t, t100 = round(e_pt - m100, 2), t1000 = round(e_pt - m1000, 2))
    }, error = function(e) NULL)
  }

  nw <- if (length(matched) >= 2L && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(64L, length(matched)) else 1L
  if (nw > 1L) gc(FALSE)
  outs <- if (nw > 1L && exists("plantmatics_par_lapply", mode = "function")) plantmatics_par_lapply(matched, run_tile_tpi, mc.cores = nw, mc.preschedule = FALSE) else lapply(matched, run_tile_tpi)
  for (to in outs) {
    if (is.null(to)) next
    ok1 <- is.finite(to$t100); if (any(ok1)) df$topo_tpi_100m[to$rows[ok1]] <- to$t100[ok1]
    ok2 <- is.finite(to$t1000); if (any(ok2)) df$topo_tpi_1000m[to$rows[ok2]] <- to$t1000[ok2]
  }
  df
}

enrich_na_substrate_and_disk_features <- function(df, env_dir = "data/environmental", demo = FALSE, allow_live_sda = FALSE) {
  if (is.null(df) || !is.data.frame(df) || nrow(df) == 0L) return(df)
  df <- extract_transboundary_na_substrate_layers(df, env_dir = env_dir, demo = demo)
  df <- extract_multiscale_dem_tpi(df, env_dir = env_dir, demo = demo)
  df <- extract_ssurgo_uncertainty_disk_probs(df, demo = demo, allow_live_sda = allow_live_sda)
  pw <- compute_uncertainty_disk_precision_weights(df, train_max_unc_m = 2500.0, passive_max_unc_m = 5000.0)
  df$disk_radius_m <- pw$disk_radius_m
  df$is_disk_train_eligible <- pw$is_train_eligible
  df$is_disk_passive_eligible <- pw$is_passive_eligible
  df$disk_precision_weight <- pw$precision_weight
  df
}

