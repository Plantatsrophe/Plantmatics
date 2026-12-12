# Step 05 Coordinate Quarantine & Azonal-Aware Environmental MCD Screening
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)

.NA_HERBARIUM_ROOFTOPS <- data.frame(
  code = c("NCU", "DUKE", "NCSC", "NY", "GH", "US", "MO", "F", "PH", "BRIT", "TEX", "WIS",
           "MIN", "TENN", "GA", "WILLI", "LSU", "CM", "MU", "CSCN", "DAO", "CAN", "MT", "TRT"),
  lat = c(35.9108, 36.0014, 35.7877, 40.8623, 42.3785, 38.8889, 38.6128, 41.8663,
          39.9571, 32.7397, 30.2850, 43.0742, 44.9845, 35.9544, 33.9480, 37.2707,
          30.4133, 40.4433, 39.5097, 42.8186, 45.3920, 45.3920, 45.5569, 43.6677),
  lon = c(-79.0505, -78.9382, -78.6703, -73.8803, -71.1160, -77.0260, -90.2594, -87.6170,
          -75.1714, -97.3631, -97.7340, -89.4012, -93.1832, -83.9295, -83.3773, -76.7153,
          -91.1800, -79.9496, -84.7345, -103.0005, -75.7160, -75.7160, -73.5575, -79.3948),
  stringsAsFactors = FALSE
)

.coerce_bool_flag_vec <- function(x, n) {
  if (n <= 0L) return(logical(0))
  if (exists("coerce_bool_vec_r", mode = "function")) return(coerce_bool_vec_r(x, n = n))
  if (is.null(x) || length(x) == 0L) return(rep(FALSE, n))
  if (length(x) != n) x <- rep_len(x, n)
  if (is.logical(x)) return(!is.na(x) & x)
  if (is.numeric(x) || is.integer(x)) return(!is.na(x) & is.finite(x) & (x != 0))
  sx <- tolower(trimws(as.character(x))); !is.na(sx) & (sx %in% c("true", "1", "1.0", "t", "yes"))
}

.resolve_type_flag_vec <- function(df, is_type_vec = NULL) {
  n <- if (is.data.frame(df)) nrow(df) else 0L
  if (n == 0L) return(logical(0))
  if (!is.null(is_type_vec) && length(is_type_vec) == n) return(.coerce_bool_flag_vec(is_type_vec, n))
  if (exists(".identify_type_specimen_vec", mode = "function")) {
    t_res <- tryCatch(.identify_type_specimen_vec(df), error = function(e) NULL)
    if (!is.null(t_res$is_type_specimen) && length(t_res$is_type_specimen) == n) return(.coerce_bool_flag_vec(t_res$is_type_specimen, n))
  }
  if ("is_type_specimen" %in% names(df)) return(.coerce_bool_flag_vec(df$is_type_specimen, n))
  rep(FALSE, n)
}

.coalesce_coord_col <- function(df, cols, n) {
  out <- rep(NA_real_, n)
  for (cn in intersect(cols, names(df))) {
    v <- suppressWarnings(as.numeric(df[[cn]])); m <- !is.finite(out) & is.finite(v); if (any(m)) out[m] <- v[m]
  }
  out
}

.filter_point_mass_mat_cols <- function(Xg, max_tie_frac = 0.25) {
  if (is.null(Xg) || !is.matrix(Xg) || ncol(Xg) < 3L || !exists("screen_edaphic_point_mass_columns", mode = "function")) return(Xg)
  if (is.null(colnames(Xg))) colnames(Xg) <- paste0("V", seq_len(ncol(Xg)))
  res <- tryCatch(screen_edaphic_point_mass_columns(Xg, max_tie_frac = max_tie_frac), error = function(e) NULL); if (is.null(res)) return(Xg)
  if (is.matrix(res) || is.data.frame(res)) { m <- as.matrix(res); return(if (nrow(m) == nrow(Xg) && ncol(m) >= 1L) m else Xg) }
  sel <- if (is.list(res)) {
    k_hit <- intersect(c("kept_cols", "kept_vars", "selected_variables", "selected_vars", "keep_cols", "keep"), names(res))
    if (length(k_hit) > 0L) res[[k_hit[1L]]] else if ((is.matrix(res$X) || is.data.frame(res$X)) && nrow(res$X) == nrow(Xg) && ncol(res$X) >= 1L) return(as.matrix(res$X)) else NULL
  } else res
  if (is.character(sel) && length(intersect(sel, colnames(Xg))) >= 1L) return(Xg[, intersect(sel, colnames(Xg)), drop = FALSE])
  if (is.logical(sel) && length(sel) == ncol(Xg) && any(sel, na.rm = TRUE)) return(Xg[, !is.na(sel) & sel, drop = FALSE])
  if (is.numeric(sel)) { ix <- as.integer(sel[is.finite(sel) & sel >= 1L & sel <= ncol(Xg)]); if (length(ix) >= 1L) return(Xg[, ix, drop = FALSE]) }
  Xg
}

detect_r_centroid_or_inst_quarantine <- function(df, is_type_vec = NULL, exempt_types = FALSE) {
  if (is.null(df) || !is.data.frame(df) || nrow(df) == 0L) return(list(is_quarantined = logical(0), reason = character(0)))
  n <- nrow(df); is_t <- .resolve_type_flag_vec(df, is_type_vec = is_type_vec)
  is_q <- rep(FALSE, n); reason <- rep("", n)
  if ("is_centroid_or_inst_coord" %in% names(df)) {
    is_q <- .coerce_bool_flag_vec(df$is_centroid_or_inst_coord, n)
    if ("coord_quarantine_reason" %in% names(df)) { r_raw <- trimws(as.character(df$coord_quarantine_reason)); r_raw[is.na(r_raw)] <- ""; reason <- r_raw }
    reason[!is_q] <- ""; need_def <- is_q & !nzchar(reason); if (any(need_def)) reason[need_def] <- "centroid_or_inst_flagged"
  }
  if (any(!is_q) && "locality" %in% names(df) && any(c("decimalLatitude", "latitude") %in% names(df)) && any(c("decimalLongitude", "longitude") %in% names(df))) {
    lat_v <- .coalesce_coord_col(df, c("decimalLatitude", "latitude"), n)
    lon_v <- .coalesce_coord_col(df, c("decimalLongitude", "longitude"), n)
    loc_v <- as.character(df$locality); loc_v[is.na(loc_v)] <- ""
    hab_v <- if ("habitat" %in% names(df)) as.character(df$habitat) else rep("", n); hab_v[is.na(hab_v)] <- ""
    wild_rx <- paste0(
      "(^|[^A-Za-z])([0-9]+(\\.[0-9]+)?[[:space:]]*(km|mi|miles?|meters?|m|ft|yds?)([^A-Za-z]|$)|",
      "(north|south|east|west|ne|nw|se|sw|nne|nnw|ene|ese|sse|ssw|wnw|wsw)[[:space:]]+of|",
      "along|creek|stream|river|branch|brook|seep|fen|bog|swamp|marsh|floodplain|bottomland|wetland|",
      "outcrop|flatrock|glade|bluff|cliff|talus|ridge|slope|ravine|hollow|gorge|cove|forest|woods|",
      "woodland|meadow|prairie|savanna|barren|trail|roadside|hwy|highway|preserve|natural[[:space:]]+area|",
      "granite|gneiss|limestone|shale|serpentine|diabase|sandstone)([^A-Za-z]|$)"
    )
    cand_idx <- which((!is_q) & is.finite(lat_v) & is.finite(lon_v) & abs(lat_v) <= 90.0 & abs(lon_v) <= 180.0 &
                      (!isTRUE(exempt_types) | !is_t) & !grepl(wild_rx, trimws(paste(loc_v, hab_v)), ignore.case = TRUE))
    if (length(cand_idx) > 0L) {
      d_m <- if (exists("packera_haversine_km", mode = "function")) {
        1000.0 * packera_haversine_km(lat_v[cand_idx], lon_v[cand_idx], .NA_HERBARIUM_ROOFTOPS$lat, .NA_HERBARIUM_ROOFTOPS$lon, pairwise = TRUE, earth_radius_km = 6371.0)
      } else {
        r_rad <- pi / 180.0
        lat_c <- lat_v[cand_idx] * r_rad; lon_c <- lon_v[cand_idx] * r_rad
        h_lat <- .NA_HERBARIUM_ROOFTOPS$lat * r_rad; h_lon <- .NA_HERBARIUM_ROOFTOPS$lon * r_rad
        a_m <- sin(outer(lat_c, h_lat, "-") * 0.5)^2 + outer(cos(lat_c), cos(h_lat), "*") * sin(outer(lon_c, h_lon, "-") * 0.5)^2
        2.0 * 6371000.0 * atan2(sqrt(pmax(a_m, 0.0)), sqrt(pmax(1.0 - a_m, 0.0)))
      }
      dim(d_m) <- c(length(cand_idx), nrow(.NA_HERBARIUM_ROOFTOPS))
      min_j <- apply(d_m, 1L, which.min); min_d <- d_m[cbind(seq_along(cand_idx), min_j)]
      hit <- which(is.finite(min_d) & (min_d <= 250.0))
      if (length(hit) > 0L) {
        orig_i <- cand_idx[hit]; is_q[orig_i] <- TRUE
        reason[orig_i] <- sprintf("herbarium_rooftop_%s_%.0fm", .NA_HERBARIUM_ROOFTOPS$code[min_j[hit]], min_d[hit])
      }
    }
  }
  if (isTRUE(exempt_types)) { is_q[is_t] <- FALSE; reason[is_t] <- "" }
  list(is_quarantined = is_q, reason = reason)
}

has_corroborated_azonal_habitat <- function(df) {
  if (is.null(df) || !is.data.frame(df) || nrow(df) == 0L) return(logical(0))
  n <- nrow(df); az <- rep(FALSE, n)
  for (bc in intersect(c("is_azonal_lithology", "azonal_lithology_presence_buffer", "is_rock_outcrop", "is_nwi_wetland"), names(df))) az <- az | .coerce_bool_flag_vec(df[[bc]], n)
  if ("soil_ultramafic_ni_cr_index" %in% names(df)) { ni <- suppressWarnings(as.numeric(df$soil_ultramafic_ni_cr_index)); az <- az | (is.finite(ni) & (ni >= 3.85)) }
  if ("sgmc_lithology_class" %in% names(df)) { sv <- as.character(df$sgmc_lithology_class); sv[is.na(sv)] <- ""; az <- az | grepl("(Ultramafic|Serpentine|Mafic|Diabase|Gabbro|Carbonate|Calcareous)", sv, ignore.case = TRUE) }
  if ("outcrop_class" %in% names(df)) { ov <- trimws(as.character(df$outcrop_class)); ov[is.na(ov)] <- ""; az <- az | (nzchar(ov) & (tolower(ov) != "non-outcrop matrix") & (tolower(ov) != "na")) }
  az_rx <- paste0(
    "(^|[^A-Za-z])(outcrop|flatrock|granite|gneiss|serpentine|ultramafic|diabase|gabbro|",
    "limestone|dolomite|marble|cedar[[:space:]]+glade|shale[[:space:]]+barren|",
    "bluff|cliff|talus|seep|fen|bog|pocosin|savanna|bald)([^A-Za-z]|$)"
  )
  for (tc in intersect(c("locality", "habitat", "muname"), names(df))) { tv <- as.character(df[[tc]]); tv[is.na(tv)] <- ""; az <- az | grepl(az_rx, tv, ignore.case = TRUE) }
  az
}

.protected_gps_or_dna_voucher_mask <- function(df, is_quarantined_vec = NULL) {
  if (is.null(df) || !is.data.frame(df) || nrow(df) == 0L) return(list(is_dna = logical(0), is_gps_gs = logical(0)))
  n <- nrow(df); nms <- names(df)
  is_q <- if (!is.null(is_quarantined_vec) && length(is_quarantined_vec) == n) .coerce_bool_flag_vec(is_quarantined_vec, n) else rep(FALSE, n)
  is_dna <- rep(FALSE, n)
  for (gc in intersect(c("geno_linkage_tier", "linkage_tier", "genomic_linkage_tier"), nms)) {
    gv <- trimws(as.character(df[[gc]])); gv[is.na(gv)] <- ""
    is_dna <- is_dna | grepl("^G1_Direct_Voucher|^G1_Exsiccatae", gv, ignore.case = TRUE)
  }
  if ("genetic_sample_id" %in% nms) { gid <- trimws(as.character(df$genetic_sample_id)); gid[is.na(gid) | tolower(gid) %in% c("na", "null", "none")] <- ""; is_dna <- is_dna | nzchar(gid) }
  u <- .coalesce_coord_col(df, c("coordinateUncertaintyInMeters", "coordinateUncertainty"), n)
  det_t <- if ("determiner_tier" %in% nms) as.character(df$determiner_tier) else rep("", n); det_t[is.na(det_t)] <- ""
  is_gs <- grepl("Tier_0|Tier_1|Tier_2|Gold|Silver", det_t, ignore.case = TRUE)
  is_gps_gs <- (!is_q) & is_gs & is.finite(u) & (u > 0.0) & (u <= 100.0)
  list(is_dna = is_dna & !is_q, is_gps_gs = is_gps_gs, u = u, is_gs = is_gs & !is_q)
}

screen_within_taxon_env_mcd_outliers <- function(df, X_env_mat, group_vec, active_anchor_mask, is_type_vec = NULL, p_cutoff = 0.001, min_n_group = 12L, seed = 42L) {
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  old_seed <- if (had_seed) get(".Random.seed", envir = .GlobalEnv, inherits = FALSE) else NULL
  on.exit({ if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv) else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv) }, add = TRUE)
  set.seed(as.integer(seed))

  n <- if (is.data.frame(df)) nrow(df) else if (!is.null(X_env_mat)) nrow(as.matrix(X_env_mat)) else 0L
  env_mahal_d2 <- rep(NA_real_, n); env_mcd_outlier_flag <- rep(FALSE, n)
  env_outlier_rescued_azonal <- rep(FALSE, n); raw_mcd_exceed_flag <- rep(FALSE, n)
  X_mat <- if (!is.null(X_env_mat)) as.matrix(X_env_mat) else matrix(numeric(0), nrow = 0L, ncol = 0L)
  storage.mode(X_mat) <- "double"
  is_t <- .resolve_type_flag_vec(df, is_type_vec = is_type_vec); azonal_vec <- has_corroborated_azonal_habitat(df)
  if (n == 0L || nrow(X_mat) != n || ncol(X_mat) == 0L) {
    return(list(env_mahal_d2 = env_mahal_d2, env_mcd_outlier_flag = env_mcd_outlier_flag, env_outlier_rescued_azonal = env_outlier_rescued_azonal,
                raw_mcd_exceed_flag = raw_mcd_exceed_flag, is_type_specimen = is_t, is_azonal_corroborated = azonal_vec))
  }
  q_chk <- if (is.data.frame(df)) detect_r_centroid_or_inst_quarantine(df, is_type_vec = is_t, exempt_types = FALSE)$is_quarantined else rep(FALSE, n)
  prot <- .protected_gps_or_dna_voucher_mask(df, is_quarantined_vec = q_chk)
  lat_all <- if (is.data.frame(df)) .coalesce_coord_col(df, c("decimalLatitude", "latitude"), n) else rep(NA_real_, n)
  lon_all <- if (is.data.frame(df)) .coalesce_coord_col(df, c("decimalLongitude", "longitude"), n) else rep(NA_real_, n)
  act_m <- if (is.null(active_anchor_mask)) rep(TRUE, n) else .coerce_bool_flag_vec(active_anchor_mask, n)
  grp_chr <- as.character(group_vec); act_rows <- which(act_m & !is.na(grp_chr) & nzchar(trimws(grp_chr)))

  u_grps <- unique(grp_chr[act_rows])
  eval_grp <- function(gi) {
    set.seed(as.integer(seed) + as.integer(gi) * 37L)
    g <- u_grps[gi]; idx_g <- act_rows[grp_chr[act_rows] == g]; n_g <- length(idx_g); if (n_g < as.integer(min_n_group)) return(NULL)
    Xg <- X_mat[idx_g, , drop = FALSE]
    keep_j <- vapply(seq_len(ncol(Xg)), function(j) { vj <- Xg[, j]; fin <- is.finite(vj); sum(fin) >= 2L && length(unique(vj[fin])) >= 2L && is.finite(stats::sd(vj[fin])) && stats::sd(vj[fin]) > 1e-12 }, logical(1))
    if (!any(keep_j)) return(NULL)
    Xg <- .filter_point_mass_mat_cols(Xg[, keep_j, drop = FALSE], max_tie_frac = 0.25)
    Zg <- matrix(0.0, nrow = n_g, ncol = ncol(Xg)); colnames(Zg) <- colnames(Xg)
    for (j in seq_len(ncol(Xg))) {
      vj <- Xg[, j]; fin <- is.finite(vj); mj <- stats::median(vj[fin], na.rm = TRUE); vj[!fin] <- mj
      Zg[, j] <- (vj - mj) / max(1.4826 * stats::mad(vj, constant = 1, na.rm = TRUE), 0.15 * stats::sd(vj), 1e-6)
    }
    pr <- tryCatch(stats::prcomp(Zg, center = TRUE, scale. = FALSE), error = function(e) NULL)
    if (is.null(pr) || is.null(pr$x) || ncol(pr$x) == 0L) return(NULL)
    eig_v <- pr$sdev^2; tot_v <- sum(eig_v[is.finite(eig_v)]); n_av <- sum(is.finite(pr$sdev) & (pr$sdev > 1e-6))
    if (!is.finite(tot_v) || tot_v <= 1e-12 || n_av == 0L) return(NULL)
    k_85 <- which((cumsum(eig_v) / tot_v) >= 0.85)[1L]; if (is.na(k_85)) k_85 <- length(eig_v)
    k_pc <- min(max(2L, min(4L, as.integer(floor((n_g - 4L) / 2L)))), n_av, k_85)
    if (ncol(pr$x) >= 2L && n_av >= 2L && k_pc < 2L) k_pc <- 2L
    Z_pc <- pr$x[, seq_len(k_pc), drop = FALSE]

    q_mcd <- min(n_g - 1L, max(as.integer(floor((n_g + k_pc + 1L) / 2L)), as.integer(floor(0.85 * n_g))))
    mcd_fit <- if (requireNamespace("MASS", quietly = TRUE)) tryCatch({
      fit <- MASS::cov.mcd(Z_pc, quantile.used = q_mcd)
      cm <- matrix(as.numeric(fit$cov), nrow = k_pc, ncol = k_pc); cv <- as.numeric(fit$center)
      if (length(cv) != k_pc || any(!is.finite(cv)) || any(!is.finite(cm)) || is.null(tryCatch(solve(cm), error = function(e) NULL))) stop("bad")
      list(center = cv, cov = cm)
    }, error = function(e) NULL) else NULL
    if (is.null(mcd_fit)) {
      mcd_fit <- list(center = apply(Z_pc, 2L, stats::median, na.rm = TRUE),
                      cov = diag(pmax(1.4826 * apply(Z_pc, 2L, stats::mad, constant = 1, na.rm = TRUE), 1e-3)^2, nrow = k_pc, ncol = k_pc))
    }
    d2_env <- tryCatch(stats::mahalanobis(Z_pc, mcd_fit$center, mcd_fit$cov + diag(1e-6, nrow = k_pc, ncol = k_pc)), error = function(e) rep(NA_real_, n_g))
    eff_cut <- min(0.005, max(1e-6, as.numeric(p_cutoff)))
    cand <- is.finite(d2_env) & (d2_env > stats::qchisq(1.0 - eff_cut, df = k_pc))
    gps_ok_g <- prot$is_gps_gs[idx_g]; dna_ok_g <- prot$is_dna[idx_g]; sym_bad <- rep(FALSE, n_g)
    has_ll_g <- all(is.finite(lat_all[idx_g])) && all(is.finite(lon_all[idx_g]))
    d_km <- if (has_ll_g) 111.32 * sqrt(outer(lat_all[idx_g], lat_all[idx_g], "-")^2 + (outer(lon_all[idx_g], lon_all[idx_g], "-") * cos(mean(lat_all[idx_g]) * pi / 180.0))^2) else NULL
    if (has_ll_g && ncol(Zg) >= 1L && any(cand & !dna_ok_g)) {
      for (ci in which(cand & !dna_ok_g)) {
        nbr <- which((seq_len(n_g) != ci) & (!cand) & (d_km[ci, ] <= 180.0))
        if (length(nbr) >= 4L && max(abs(Zg[ci, ] - apply(Zg[nbr, , drop = FALSE], 2L, stats::median))) > 4.5) { sym_bad[ci] <- TRUE; gps_ok_g[ci] <- FALSE }
      }
    }
    az_eff_g <- azonal_vec[idx_g]
    if (mean(az_eff_g) >= 0.70 && is.data.frame(df) && ("sgmc_lithology_class" %in% names(df))) {
      sg_g <- trimws(as.character(df$sgmc_lithology_class[idx_g])); sg_ok <- sg_g[!is.na(sg_g) & nzchar(sg_g)]
      dom_sg <- if (length(sg_ok) >= 3L) names(sort(table(sg_ok), decreasing = TRUE))[1L] else ""
      if (nzchar(dom_sg)) az_eff_g <- az_eff_g & (!is.na(sg_g) & (sg_g == dom_sg))
    }
    immune_g <- is_t[idx_g] | az_eff_g | dna_ok_g | gps_ok_g
    seed_i <- which((dna_ok_g | gps_ok_g) & !is_t[idx_g] & !az_eff_g)
    if (has_ll_g && length(seed_i) > 0L && any(cand & !immune_g & prot$is_gs[idx_g] & !sym_bad)) {
      for (ci in which(cand & !immune_g & prot$is_gs[idx_g] & !sym_bad)) {
        ns <- seed_i[d_km[ci, seed_i] <= 150.0]
        if (length(ns) > 0L && min(apply(abs(sweep(Zg[ns, , drop = FALSE], 2L, Zg[ci, ], "-")), 1L, max)) <= 2.5) immune_g[ci] <- TRUE
      }
    }
    list(idx = idx_g, d2 = round(d2_env, 4), raw = cand, res = cand & (!is_t[idx_g]) & immune_g, out = cand & (!immune_g))
  }
  nw_mcd <- if (length(u_grps) >= 2L && n >= 200L && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(64L, length(u_grps)) else 1L
  g_res <- if (nw_mcd > 1L && exists("plantmatics_par_lapply", mode = "function")) plantmatics_par_lapply(seq_along(u_grps), eval_grp, mc.cores = nw_mcd, mc.preschedule = FALSE) else lapply(seq_along(u_grps), eval_grp)
  for (gr in g_res) if (!is.null(gr)) { env_mahal_d2[gr$idx] <- gr$d2; raw_mcd_exceed_flag[gr$idx] <- gr$raw; env_outlier_rescued_azonal[gr$idx] <- gr$res; env_mcd_outlier_flag[gr$idx] <- gr$out }
  list(env_mahal_d2 = env_mahal_d2, env_mcd_outlier_flag = env_mcd_outlier_flag, env_outlier_rescued_azonal = env_outlier_rescued_azonal,
       raw_mcd_exceed_flag = raw_mcd_exceed_flag, is_type_specimen = is_t, is_azonal_corroborated = azonal_vec)
}

write_env_outlier_quarantine_audit <- function(df, screen_res, out_csv, final_anchor_mask = NULL) {
  if (is.null(df) || !is.data.frame(df)) return(invisible(NULL))
  n <- nrow(df)
  pick_scr <- function(nm, def_v) if (is.list(screen_res) && (nm %in% names(screen_res)) && length(screen_res[[nm]]) == n) screen_res[[nm]] else if (nm %in% names(df)) df[[nm]] else def_v
  is_t <- .coerce_bool_flag_vec(pick_scr("is_type_specimen", .resolve_type_flag_vec(df)), n)
  q_res <- detect_r_centroid_or_inst_quarantine(df, is_type_vec = is_t, exempt_types = FALSE)
  d2_v <- suppressWarnings(as.numeric(pick_scr("env_mahal_d2", rep(NA_real_, n))))
  mcd_f <- .coerce_bool_flag_vec(pick_scr("env_mcd_outlier_flag", rep(FALSE, n)), n)
  res_f <- .coerce_bool_flag_vec(pick_scr("env_outlier_rescued_azonal", rep(FALSE, n)), n)
  so_r <- if (exists("detect_species_adaptive_spatial_outliers", mode = "function")) tryCatch(detect_species_adaptive_spatial_outliers(df, is_type_vec = is_t), error = function(e) NULL) else NULL
  so_f <- if (!is.null(so_r) && length(so_r$spatial_outlier_flag) == n) as.logical(so_r$spatial_outlier_flag) else rep(FALSE, n)
  so_m <- if (!is.null(so_r) && length(so_r$spatial_outlier_method) == n) as.character(so_r$spatial_outlier_method) else rep("", n)
  so_tchk <- if (!is.null(so_r) && length(so_r$type_spatial_anomaly_check) == n) as.logical(so_r$type_spatial_anomaly_check) else rep(FALSE, n)
  final_anc <- if (!is.null(final_anchor_mask) && length(final_anchor_mask) == n) .coerce_bool_flag_vec(final_anchor_mask, n) else (!(q_res$is_quarantined | mcd_f | (so_f & !is_t)) | (is_t & !q_res$is_quarantined))

  status <- rep("Passive_Excluded", n); status[final_anc] <- "Active_Anchor"
  status[(!final_anc) & mcd_f] <- "Passive_Quarantined_Env_MCD"
  status[(!final_anc) & so_f & !is_t] <- "Passive_Quarantined_Spatial_Outlier"
  status[(!final_anc) & q_res$is_quarantined] <- "Passive_Quarantined_Coord"
  status[res_f & (final_anc | !q_res$is_quarantined)] <- "Azonal_Rescued"
  status[is_t & !q_res$is_quarantined] <- "Type_Immune"
  status[so_tchk] <- "Type_Spatial_Anomaly_Check"
  status[is_t & q_res$is_quarantined & !final_anc] <- "Passive_Quarantined_Type_Coord"

  sp_v <- if ("species_standardized" %in% names(df)) as.character(df$species_standardized) else rep(NA_character_, n)
  q_reas <- q_res$reason
  add_so_r <- so_f & !nzchar(q_reas) & nzchar(so_m)
  if (any(add_so_r)) q_reas[add_so_r] <- paste0("spatial_outlier:", so_m[add_so_r])
  audit_df <- data.frame(
    catalogNumber = if ("catalogNumber" %in% names(df)) as.character(df$catalogNumber) else as.character(seq_len(n)),
    species_standardized = sp_v, analysis_group = if ("analysis_group" %in% names(df)) as.character(df$analysis_group) else sp_v,
    is_type_specimen = is_t, is_centroid_or_inst_coord = q_res$is_quarantined, coord_quarantine_reason = q_reas,
    env_mahal_d2 = d2_v, env_mcd_outlier_flag = mcd_f, env_outlier_rescued_azonal = res_f,
    final_anchor_status = status, stringsAsFactors = FALSE
  )
  if (!is.null(out_csv) && nzchar(trimws(as.character(out_csv)))) {
    dir.create(dirname(out_csv), recursive = TRUE, showWarnings = FALSE)
    if (exists("write_csv_atomic", mode = "function")) {
      write_csv_atomic(audit_df, out_csv, demo = FALSE)
    } else {
      tmp_csv <- paste0(out_csv, ".tmp"); utils::write.csv(audit_df, tmp_csv, row.names = FALSE, na = ""); file.rename(tmp_csv, out_csv)
    }
  }
  invisible(audit_df)
}
