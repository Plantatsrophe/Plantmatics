if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/ecology/niche_and_sdm/step05_mst_disjunction_utils.R
# Zahn (1971) scale-free depth-2 MST + Phillips et al. (2009) target-group
# absence + Anderson et al. (2002) suitability-trough allopatry detector.
# ==============================================================================

if (!exists("evaluate_biological_allopatry_barrier_r", mode = "function")) {
  for (.p_al in c("plantmatics/ecology/niche_and_sdm/step05_allopatry_barrier_test.R", file.path(dirname(c(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), unlist(lapply(sys.frames(), function(fr) fr$ofile)))), "step05_allopatry_barrier_test.R"))) {
    if (!is.na(.p_al) && nzchar(.p_al) && file.exists(.p_al)) { source(.p_al); break }
  }
}

.mst_haversine_mat <- function(coords_a, coords_b = NULL) {
  if (exists("compute_haversine_dist_km_matrix", mode = "function")) {
    return(compute_haversine_dist_km_matrix(coords_a, coords_b))
  }
  cb <- if (is.null(coords_b)) coords_a else coords_b
  if (exists(".allo_haversine_km", mode = "function")) {
    return(.allo_haversine_km(as.numeric(coords_a[, 1L]), as.numeric(coords_a[, 2L]), as.numeric(cb[, 1L]), as.numeric(cb[, 2L])))
  }
  packera_haversine_km(as.numeric(coords_a[, 2L]), as.numeric(coords_a[, 1L]), as.numeric(cb[, 2L]), as.numeric(cb[, 1L]), pairwise = TRUE)
}

.zahn_bfs_local_edges <- function(start_node, drop_e, mu, mv, mw, max_depth = 2L) {
  n_e <- length(mu)
  q_node <- c(start_node)
  q_dep <- c(0L)
  vis_nodes <- c(start_node)
  used_e <- rep(FALSE, n_e)
  used_e[drop_e] <- TRUE
  loc_w <- numeric(0)
  hd <- 1L
  while (hd <= length(q_node)) {
    cur <- q_node[hd]
    dep <- q_dep[hd]
    hd <- hd + 1L
    if (dep >= max_depth) next
    inc <- which(!used_e & (mu == cur | mv == cur))
    for (ei in inc) {
      used_e[ei] <- TRUE
      loc_w <- c(loc_w, mw[ei])
      nxt <- if (mu[ei] == cur) mv[ei] else mu[ei]
      if (!(nxt %in% vis_nodes)) {
        vis_nodes <- c(vis_nodes, nxt)
        q_node <- c(q_node, nxt)
        q_dep <- c(q_dep, dep + 1L)
      }
    }
  }
  loc_w
}

.resolve_dynamic_disjunct_sector_label <- function(la_min, lo_min, la_maj, lo_maj, reg_min, reg_maj) {
  dlat <- mean(la_min, na.rm = TRUE) - mean(la_maj, na.rm = TRUE)
  dlon <- (mean(lo_min, na.rm = TRUE) - mean(lo_maj, na.rm = TRUE)) * cos(mean(c(la_min, la_maj), na.rm = TRUE) * pi / 180.0)
  ang <- (atan2(dlon, dlat) * 180.0 / pi + 360.0) %% 360.0
  card_dirs <- c("Northern", "Northeastern", "Eastern", "Southeastern", "Southern", "Southwestern", "Western", "Northwestern")
  card_tok <- card_dirs[as.integer(floor(((ang + 22.5) %% 360.0) / 45.0)) + 1L]

  clean_r <- function(x) {
    s <- trimws(as.character(x))
    s <- s[!is.na(s) & nzchar(s) & !(toupper(s) %in% c("NA", "NAN", "NONE", "NULL", "UNKNOWN", "OTHER_US", "UNASSIGNED_NA"))]
    s
  }
  rmn <- clean_r(reg_min)
  rmj <- clean_r(reg_maj)
  dom_min <- if (length(rmn) > 0L) names(sort(table(rmn), decreasing = TRUE))[1L] else ""
  dom_maj <- if (length(rmj) > 0L) names(sort(table(rmj), decreasing = TRUE))[1L] else ""
  if (nzchar(dom_min) && dom_min != dom_maj) {
    eco_tok <- gsub("_+", "_", gsub("[^A-Za-z0-9_]+", "_", dom_min))
    eco_tok <- sub("^_|_$", "", eco_tok)
    if (nchar(eco_tok) > 36L) eco_tok <- sub("_[^_]*$", "", substr(eco_tok, 1L, 36L))
    card_root <- sub("ern$", "", card_tok, ignore.case = TRUE)
    has_dir_adj <- grepl("^((North|South|East|West)ern|(Northeast|Northwest|Southeast|Southwest)(ern)?)_", eco_tok, ignore.case = TRUE)
    if (has_dir_adj || (nzchar(card_root) && grepl(sprintf("^%s(ern)?(_|$)", card_root), eco_tok, ignore.case = TRUE))) {
      return(sprintf("%s_Disjunct", eco_tok))
    }
    return(sprintf("%s_%s_Disjunct", card_tok, eco_tok))
  }
  sprintf("%s_Disjunct_Sector", card_tok)
}

compute_geographic_disjunction_audit <- function(
  df,
  min_gap_km = NULL,
  min_gap_ratio = 2.5,
  zahn_k = 2.0,
  zahn_depth = 2L,
  env_dir = "data/environmental",
  db_path = "",
  demo = FALSE,
  target_group_df = NULL,
  bg_coords = NULL,
  bg_env = NULL
) {
  n <- if (is.data.frame(df)) nrow(df) else 0L
  empty_sum <- data.frame(
    Taxon = character(0), N_Georef_Clean = integer(0), Max_MST_Gap_km = numeric(0),
    Q90_MST_Edge_km = numeric(0), Gap_Ratio = numeric(0), Zahn_Local_Ratio = numeric(0),
    Zahn_Inconsistent = logical(0), N_Primary_Sector = integer(0), N_Disjunct_Sector = integer(0),
    Disjunction_Sector = character(0), Has_Major_Disjunction = logical(0),
    Allopatry_TG_N = integer(0), Allopatry_TG_P = numeric(0), Allopatry_Trough_P = numeric(0),
    Allopatry_Status = character(0), Is_Verified_Biological_Allopatry = logical(0), stringsAsFactors = FALSE
  )
  if (n == 0L) return(list(sector_vec = character(0), gap_km_vec = numeric(0), summary_df = empty_sum, allopatry_audit = list()))
  la <- if ("decimalLatitude" %in% names(df)) suppressWarnings(as.numeric(df$decimalLatitude)) else if ("latitude" %in% names(df)) suppressWarnings(as.numeric(df$latitude)) else rep(NA_real_, n)
  lo <- if ("decimalLongitude" %in% names(df)) suppressWarnings(as.numeric(df$decimalLongitude)) else if ("longitude" %in% names(df)) suppressWarnings(as.numeric(df$longitude)) else rep(NA_real_, n)
  has_xy <- is.finite(la) & is.finite(lo) & !(abs(la) < 1e-4 & abs(lo) < 1e-4)
  fl <- if (exists(".step05_anchor_flags", mode = "function")) .step05_anchor_flags(df, min_edaph_n = 4L) else list(quar = rep(FALSE, n), open_h = rep(FALSE, n), cl_noise = rep(FALSE, n))
  sp_v <- if ("species_standardized" %in% names(df)) as.character(df$species_standardized) else rep("Unknown", n)
  st_v <- if ("stateProvince" %in% names(df)) toupper(trimws(ifelse(is.na(df$stateProvince), "", as.character(df$stateProvince)))) else rep("", n)
  reg_v <- if ("regional_group" %in% names(df)) as.character(df$regional_group) else rep("", n)
  sec_vec <- rep(NA_character_, n)
  gap_vec <- rep(NA_real_, n)
  sum_rows <- list(); allo_map <- list()

  # Pre-load shared target-group vouchers & background quadrature ONCE on main process before fork()
  tg_shared <- if (!is.null(target_group_df)) target_group_df else if (exists("load_congeneric_target_group_vouchers_r", mode = "function")) load_congeneric_target_group_vouchers_r(db_path = db_path, demo = demo) else NULL
  bg_c_sh <- bg_coords; bg_e_sh <- bg_env
  if ((is.null(bg_c_sh) || is.null(bg_e_sh)) && !isTRUE(demo) && exists("build_or_load_na_bg_quadrature_r", mode = "function")) {
    q_sh <- tryCatch(build_or_load_na_bg_quadrature_r(env_dir = env_dir, demo = FALSE), error = function(e) NULL)
    if (is.list(q_sh) && is.data.frame(q_sh$df)) {
      bc_sh <- if (!is.null(q_sh$coords)) q_sh$coords else if (all(c("longitude", "latitude") %in% names(q_sh$df))) cbind(as.numeric(q_sh$df$longitude), as.numeric(q_sh$df$latitude)) else NULL
      if (!is.null(bc_sh)) { bg_c_sh <- bc_sh; bg_e_sh <- q_sh$df }
    }
  }
  eff_gap_floor <- if (!is.null(min_gap_km) && is.finite(as.numeric(min_gap_km))) max(15.0, as.numeric(min_gap_km)) else 15.0

  valid_taxa <- sort(unique(sp_v[!is.na(sp_v) & nzchar(sp_v) & sp_v != "Unknown"]))
  eval_tx <- function(tx) {
    sp_idx <- which(sp_v == tx)
    g_idx <- sp_idx[has_xy[sp_idx] & !fl$quar[sp_idx] & !fl$open_h[sp_idx] & !fl$cl_noise[sp_idx]]
    ng <- length(g_idx)
    if (ng < 12L) return(NULL)
    D_km <- .mst_haversine_mat(cbind(longitude = lo[g_idx], latitude = la[g_idx]))
    diag(D_km) <- Inf
    in_t <- logical(ng); in_t[1L] <- TRUE
    mu <- integer(ng - 1L); mv <- integer(ng - 1L); mw <- numeric(ng - 1L)
    bd <- D_km[1L, ]; bp <- rep(1L, ng)
    for (ei in seq_len(ng - 1L)) {
      cd <- which(!in_t)
      pk <- cd[which.min(bd[cd])[1L]]
      mu[ei] <- bp[pk]; mv[ei] <- pk; mw[ei] <- bd[pk]; in_t[pk] <- TRUE
      rm_i <- which(!in_t)
      if (length(rm_i) > 0L) {
        im <- rm_i[D_km[pk, rm_i] < bd[rm_i]]
        if (length(im) > 0L) { bd[im] <- D_km[pk, im]; bp[im] <- pk }
      }
    }

    # Log2-capped minimum disjunct component size: prevents huge-N species from hiding genuine 4-8 sheet disjunctions
    min_cl <- min(8L, max(3L, as.integer(floor(log2(as.numeric(ng))))))
    best_e <- NA_integer_; comp_a <- integer(0)
    for (ei in order(mw, decreasing = TRUE)) {
      vis <- logical(ng); q <- mu[ei]; vis[q] <- TRUE; hd <- 1L
      while (hd <= length(q)) {
        cur <- q[hd]; hd <- hd + 1L
        nb <- c(mv[mu == cur & seq_along(mu) != ei], mu[mv == cur & seq_along(mv) != ei])
        nb <- nb[!vis[nb]]
        if (length(nb) > 0L) { vis[nb] <- TRUE; q <- c(q, nb) }
      }
      ca <- which(vis)
      if (min(length(ca), ng - length(ca)) >= min_cl) { best_e <- ei; comp_a <- ca; break }
    }
    if (is.na(best_e)) return(NULL)
    comp_b <- setdiff(seq_len(ng), comp_a)
    if (length(comp_a) <= length(comp_b)) { min_c <- comp_a; maj_c <- comp_b } else { min_c <- comp_b; maj_c <- comp_a }

    q90_w <- as.numeric(stats::quantile(mw, probs = 0.90, names = FALSE))
    g_km <- mw[best_e]
    g_rat <- g_km / max(q90_w, 10.0)

    # Zahn (1971) local depth-2 neighborhood inconsistency on both endpoints of the cut edge
    ew_u <- .zahn_bfs_local_edges(mu[best_e], best_e, mu, mv, mw, max_depth = as.integer(zahn_depth))
    ew_v <- .zahn_bfs_local_edges(mv[best_e], best_e, mu, mv, mw, max_depth = as.integer(zahn_depth))
    glob_med <- stats::median(mw[-best_e], na.rm = TRUE)
    glob_sd <- stats::sd(mw[-best_e], na.rm = TRUE); if (!is.finite(glob_sd)) glob_sd <- 0.0
    mu_u <- if (length(ew_u) >= 2L) mean(ew_u) else if (length(ew_u) == 1L) ew_u[1L] else glob_med
    sd_u <- if (length(ew_u) >= 2L) stats::sd(ew_u) else glob_sd
    mu_v <- if (length(ew_v) >= 2L) mean(ew_v) else if (length(ew_v) == 1L) ew_v[1L] else glob_med
    sd_v <- if (length(ew_v) >= 2L) stats::sd(ew_v) else glob_sd
    if (!is.finite(sd_u)) sd_u <- 0.0
    if (!is.finite(sd_v)) sd_v <- 0.0
    zahn_ratio <- g_km / max(mu_u, mu_v, 10.0)
    zahn_ok <- is.finite(g_km) && (g_km >= eff_gap_floor) && (g_km > mu_u + zahn_k * sd_u) && (g_km > mu_v + zahn_k * sd_v) && (zahn_ratio >= min_gap_ratio)
    allo_res <- if (zahn_ok && (g_rat >= min_gap_ratio) && exists("evaluate_biological_allopatry_barrier_r", mode = "function")) {
      evaluate_biological_allopatry_barrier_r(
        coords_a = cbind(lo[g_idx[maj_c]], la[g_idx[maj_c]]),
        coords_b = cbind(lo[g_idx[min_c]], la[g_idx[min_c]]),
        focal_taxon = tx,
        env_a = df[g_idx[maj_c], , drop = FALSE],
        env_b = df[g_idx[min_c], , drop = FALSE],
        bg_coords = bg_c_sh, bg_env = bg_e_sh,
        target_group_df = tg_shared, db_path = db_path, env_dir = env_dir,
        zahn_metrics = list(g_km = g_km, zahn_ratio = zahn_ratio, zahn_ok = zahn_ok),
        demo = demo
      )
    } else list(is_verified_biological_allopatry = FALSE, status = "Continuous_Spatial_Graph", target_group_n = NA_integer_, target_group_p = NA_real_, suitability_trough_p = NA_real_)
    is_disj <- isTRUE(allo_res$is_verified_biological_allopatry) && is.finite(g_km) && (g_km >= eff_gap_floor) && (g_rat >= min_gap_ratio) && zahn_ok
    sec_lbl <- if (is_disj) {
      .resolve_dynamic_disjunct_sector_label(
        la[g_idx[min_c]], lo[g_idx[min_c]], la[g_idx[maj_c]], lo[g_idx[maj_c]],
        reg_v[g_idx[min_c]], reg_v[g_idx[maj_c]]
      )
    } else "Continuous_Range"
    sec_idx <- integer(0)
    if (is_disj) {
      sec_idx <- g_idx[min_c]
      min_st <- unique(st_v[g_idx[min_c]][nzchar(st_v[g_idx[min_c]])])
      maj_st <- unique(st_v[g_idx[maj_c]][nzchar(st_v[g_idx[maj_c]])])
      rem_xy <- setdiff(sp_idx[has_xy[sp_idx]], g_idx)
      if (length(rem_xy) > 0L) {
        d_mn <- apply(.mst_haversine_mat(cbind(lo[rem_xy], la[rem_xy]), cbind(lo[g_idx[min_c]], la[g_idx[min_c]])), 1L, min, na.rm = TRUE)
        d_mj <- apply(.mst_haversine_mat(cbind(lo[rem_xy], la[rem_xy]), cbind(lo[g_idx[maj_c]], la[g_idx[maj_c]])), 1L, min, na.rm = TRUE)
        sec_idx <- unique(c(sec_idx, rem_xy[is.finite(d_mn) & is.finite(d_mj) & (d_mn < d_mj)]))
      }
      ug_sp <- sp_idx[!has_xy[sp_idx] & nzchar(st_v[sp_idx]) & (st_v[sp_idx] %in% setdiff(min_st, maj_st))]
      if (length(ug_sp) > 0L) sec_idx <- unique(c(sec_idx, ug_sp))
    }
    list(
      tx = tx, sp_idx = sp_idx, g_km = round(g_km, 2), sec_idx = sec_idx, sec_lbl = sec_lbl, allo = allo_res,
      row = data.frame(
        Taxon = tx, N_Georef_Clean = ng, Max_MST_Gap_km = round(g_km, 2),
        Q90_MST_Edge_km = round(q90_w, 2), Gap_Ratio = round(g_rat, 3),
        Zahn_Local_Ratio = round(zahn_ratio, 3), Zahn_Inconsistent = isTRUE(zahn_ok),
        N_Primary_Sector = length(maj_c), N_Disjunct_Sector = length(min_c),
        Disjunction_Sector = sec_lbl, Has_Major_Disjunction = is_disj,
        Allopatry_TG_N = if (!is.null(allo_res$target_group_n)) as.integer(allo_res$target_group_n) else NA_integer_,
        Allopatry_TG_P = if (!is.null(allo_res$target_group_p)) as.numeric(allo_res$target_group_p) else NA_real_,
        Allopatry_Trough_P = if (!is.null(allo_res$suitability_trough_p)) as.numeric(allo_res$suitability_trough_p) else NA_real_,
        Allopatry_Status = as.character(allo_res$status),
        Is_Verified_Biological_Allopatry = isTRUE(is_disj), stringsAsFactors = FALSE
      )
    )
  }
  nw_m <- if (length(valid_taxa) >= 2L && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(64L, length(valid_taxa)) else 1L
  tx_res <- if (nw_m > 1L && exists("plantmatics_par_lapply", mode = "function")) plantmatics_par_lapply(valid_taxa, eval_tx, mc.cores = nw_m, mc.preschedule = FALSE) else lapply(valid_taxa, eval_tx)
  for (tr in tx_res) {
    if (is.null(tr)) next
    gap_vec[tr$sp_idx] <- tr$g_km
    if (length(tr$sec_idx) > 0L) sec_vec[tr$sec_idx] <- tr$sec_lbl
    allo_map[[tr$tx]] <- tr$allo
    sum_rows[[length(sum_rows) + 1L]] <- tr$row
  }
  list(
    sector_vec = sec_vec,
    gap_km_vec = gap_vec,
    summary_df = if (length(sum_rows) > 0L) do.call(rbind, sum_rows) else empty_sum,
    allopatry_audit = allo_map
  )
}
