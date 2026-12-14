if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/synthesis/discovery/step07_scale_free_spatial_gate.R
# Objective Scale-Free Spatial & Ecological Disjunction Gate shared by Stage 6B
# PU partitioning (`step07_infraspecific_pu_utils.R`) and Phase C3 follow-up
# voucher recruitment (`step07_followup_voucher_recruitment.R`).
# Zero hardcoded kilometer caps:
#   - N >= 4 anchor gatherings: local depth-2 Zahn (1971) Prim MST edge test +
#     Chapman (2005) Reverse-Jackknife gap test intersected (AND) with empirical
#     climate, rhizosphere, and SGMC bedrock lithology envelopes.
#   - N < 4 anchor gatherings: exact EPA Level IV ecoregion + SGMC bedrock unit
#     polygon containment (or exact verified anchor county).
#   - Ungeoreferenced / county-centroid sheets: split strictly into
#     Ungeoreferenced_Anchor_County vs. Ungeoreferenced_Outside_Anchor_County.
# Pure POSIX ERE compliant (zero Perl escapes).
# ==============================================================================

if (!exists("clean_nonempty_chr_r", mode = "function") && file.exists("plantmatics/core/r_bridge/db_r_common_utils.R")) {
  source("plantmatics/core/r_bridge/db_r_common_utils.R")
}
if (!exists("infer_gis_habitat_archetype_r", mode = "function") && file.exists("plantmatics/synthesis/discovery/step07_habitat_archetype_utils.R")) {
  source("plantmatics/synthesis/discovery/step07_habitat_archetype_utils.R")
}

.REC_EDAPH_COLS <- c(
  "fine_soil_ph", "fine_soil_sand", "fine_soil_clay", "fine_bedrock_depth_cm",
  "dtb_abs_cm_250m", "ssurgo_disk_outcrop_prob", "outcrop_ler_10km",
  "fine_rock_outcrop_prob", "lithic_outcrop_index", "log_dtb_abs_cm",
  "soil_ca_mg_molar_ratio", "soil_ultramafic_ni_cr_index", "topo_tri_500m"
)
.REC_CLIM_COLS <- c(
  "bio1_temp_mean", "bio4_temp_seasonality", "bio12_precip_annual",
  "bio15_precip_seasonality", "elevation_m"
)

.rec_nz <- function(x) {
  if (exists("clean_nonempty_chr_r", mode = "function")) return(clean_nonempty_chr_r(x))
  s <- trimws(as.character(x)); s[is.na(s) | toupper(s) %in% c("NA", "NAN", "NONE", "NULL")] <- ""; s
}
.rec_bool <- function(df, col, n) {
  if (!(col %in% names(df))) return(rep(FALSE, n))
  v <- df[[col]]
  if (is.logical(v)) return(!is.na(v) & v)
  if (is.numeric(v)) return(is.finite(v) & v != 0)
  tolower(.rec_nz(v)) %in% c("1", "true", "t", "yes", "y")
}
.rec_num <- function(df, cols, n) {
  for (cl in cols) if (cl %in% names(df)) return(suppressWarnings(as.numeric(df[[cl]])))
  rep(NA_real_, n)
}
.rec_chr <- function(df, cols, n) {
  for (cl in cols) {
    if (cl %in% names(df)) {
      v <- .rec_nz(df[[cl]])
      if (any(nzchar(v))) return(v)
    }
  }
  rep("", n)
}
.rec_norm_reg <- function(x) {
  s <- gsub("^_+|_+$", "", gsub("[^a-z0-9]+", "_", tolower(.rec_nz(x))))
  s[s %in% c("", "unassigned", "unknown", "unknown_ecoregion", "other_us", "unassigned_na")] <- ""
  s
}
.rec_norm_state <- function(x) {
  s <- gsub("[[:space:]]+", " ", trimws(tolower(.rec_nz(x))))
  s[s %in% c("", "unknown", "unspecified", "none", "na")] <- ""
  s
}
.rec_norm_county <- function(x) {
  s <- gsub("[[:space:]]+(county|parish|borough|municipality|co[.]?)$", "", trimws(tolower(.rec_nz(x))))
  s <- gsub("[^a-z0-9]+", " ", s)
  s <- gsub("^[[:space:]]+|[[:space:]]+$", "", gsub("[[:space:]]+", " ", s))
  s[s %in% c("", "unknown", "unspecified", "none", "na")] <- ""
  s
}
.rec_county_key <- function(st_v, cty_v) {
  st <- .rec_norm_state(st_v); ct <- .rec_norm_county(cty_v)
  ifelse(nzchar(st) & nzchar(ct), paste0(st, "||", ct), "")
}
.rec_norm_lith <- function(df, n) {
  for (cl in c("sgmc_lithology_class", "sgmc_lithology", "macrostrat_lith_class")) {
    if (cl %in% names(df)) {
      v <- tolower(.rec_nz(df[[cl]]))
      v[v %in% c("", "unknown", "unclassified", "unassigned", "na", "none")] <- ""
      if (any(nzchar(v))) return(v)
    }
  }
  if ("ecotype_regime" %in% names(df)) {
    v <- tolower(.rec_nz(df[["ecotype_regime"]]))
    non_empty <- v[nzchar(v)]
    if (length(non_empty) > 0L && mean(grepl("^[a-z]+[[:space:]]+[a-z-]+", non_empty)) < 0.25) {
      v[v %in% c("", "unknown", "unassigned", "na", "none")] <- ""
      return(v)
    }
  }
  rep("", n)
}
.rec_parse_set <- function(txt) {
  s <- .rec_nz(txt)
  if (!nzchar(s)) return(character(0))
  v <- trimws(unlist(strsplit(s, "[;|,]+")))
  unique(v[nzchar(v)])
}
.rec_hav_mat <- function(lat1, lon1, lat2, lon2) {
  rad <- pi / 180.0
  dl <- outer(lat1 * rad, lat2 * rad, "-")
  dn <- outer(lon1 * rad, lon2 * rad, "-")
  a <- sin(dl / 2.0)^2 + outer(cos(lat1 * rad), cos(lat2 * rad), "*") * sin(dn / 2.0)^2
  matrix(6371.0088 * 2.0 * asin(pmin(1.0, sqrt(pmax(0.0, as.numeric(a))))), nrow = length(lat1), ncol = length(lat2))
}
.rec_prim_mst <- function(D_mat) {
  ng <- nrow(D_mat)
  if (ng < 2L) return(list(u = integer(0), v = integer(0), w = numeric(0)))
  diag(D_mat) <- Inf
  in_t <- logical(ng); in_t[1L] <- TRUE
  mu <- integer(ng - 1L); mv <- integer(ng - 1L); mw <- numeric(ng - 1L)
  bd <- D_mat[1L, ]; bp <- rep(1L, ng)
  for (ei in seq_len(ng - 1L)) {
    cd <- which(!in_t); pk <- cd[which.min(bd[cd])[1L]]
    mu[ei] <- bp[pk]; mv[ei] <- pk; mw[ei] <- bd[pk]; in_t[pk] <- TRUE
    rm_i <- which(!in_t)
    if (length(rm_i) > 0L) {
      better <- D_mat[pk, rm_i] < bd[rm_i]
      if (any(better)) { bd[rm_i[better]] <- D_mat[pk, rm_i[better]]; bp[rm_i[better]] <- pk }
    }
  }
  list(u = mu, v = mv, w = mw)
}
.rec_zahn_local_w <- function(start_node, mu, mv, mw, max_depth = 2L) {
  n_e <- length(mu)
  if (n_e == 0L) return(numeric(0))
  q_n <- c(start_node); q_d <- c(0L); vis <- c(start_node); used <- rep(FALSE, n_e)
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
.rec_rjk_exceeds <- function(vals, test_val) {
  fin <- sort(vals[is.finite(vals)])
  nf <- length(fin)
  if (nf < 3L || !is.finite(test_val) || test_val <= max(fin)) return(FALSE)
  all_v <- c(fin, test_val)
  gaps <- diff(all_v)
  mg <- mean(gaps); sg <- stats::sd(gaps); if (!is.finite(sg)) sg <- 0.0
  t_crit <- 0.95 * sqrt(as.numeric(length(all_v))) + 0.2
  thr <- mg + t_crit * max(sg, 1e-6)
  (test_val - fin[nf]) > thr
}
.rec_robust_env_z <- function(df, anchor_idx, cand_idx, cols) {
  use_c <- intersect(cols, names(df))
  n_out <- length(cand_idx)
  if (length(use_c) == 0L || length(anchor_idx) < 1L || n_out == 0L) return(rep(NA_real_, n_out))
  z_list <- list()
  for (cl in use_c) {
    v_all <- suppressWarnings(as.numeric(df[[cl]])); v_all <- v_all[is.finite(v_all)]
    va <- suppressWarnings(as.numeric(df[[cl]][anchor_idx])); va <- va[is.finite(va)]
    if (length(va) < 1L || length(v_all) < 3L) next
    med_a <- stats::median(va)
    sc_coh <- max(1.4826 * stats::mad(v_all, constant = 1.0), stats::sd(v_all), 0.1, na.rm = TRUE)
    sc_anc <- if (length(va) >= 2L) max(1.4826 * stats::mad(va, constant = 1.0), stats::sd(va), 0.0, na.rm = TRUE) else 0.0
    sc_a <- max(sc_anc, 0.25 * sc_coh)
    if (!is.finite(sc_a) || sc_a <= 1e-6) next
    vc <- suppressWarnings(as.numeric(df[[cl]][cand_idx]))
    z_list[[cl]] <- abs(vc - med_a) / sc_a
  }
  if (length(z_list) == 0L) return(rep(NA_real_, n_out))
  zm <- do.call(cbind, z_list)
  vapply(seq_len(n_out), function(i) {
    r <- zm[i, ]; f <- r[is.finite(r)]
    if (length(f) == 0L) NA_real_ else sqrt(mean(f^2))
  }, numeric(1L))
}
.rec_empirical_fallback_cluster_km <- function(lat_v, lon_v, geo_ok, l4_v, anc_l4, anchor_idx) {
  pool <- which(geo_ok & (if (length(anc_l4) > 0L) (l4_v %in% anc_l4) else TRUE))
  if (length(pool) < 4L) pool <- which(geo_ok)
  if (length(pool) > 250L) pool <- pool[seq(1L, length(pool), length.out = 250L)]
  if (length(pool) >= 3L) {
    D_p <- .rec_hav_mat(lat_v[pool], lon_v[pool], lat_v[pool], lon_v[pool])
    diag(D_p) <- Inf
    nns <- apply(D_p, 1L, min)
    med_nn <- stats::median(nns[is.finite(nns) & nns > 0], na.rm = TRUE)
    if (is.finite(med_nn) && med_nn > 0) return(med_nn)
  }
  anc_g <- anchor_idx[geo_ok[anchor_idx]]
  if (length(anc_g) >= 2L) {
    D_a <- .rec_hav_mat(lat_v[anc_g], lon_v[anc_g], lat_v[anc_g], lon_v[anc_g])
    mx <- max(D_a[is.finite(D_a)], na.rm = TRUE)
    if (is.finite(mx) && mx > 0) return(mx)
  }
  NA_real_
}

compute_scale_free_spatial_eco_gate_r <- function(
  df, anchor_idx, cand_idx,
  min_n_spatial = 4L, zahn_k = 2.0, min_zahn_ratio = 2.5, min_cluster_gatherings = 3L,
  geno_g1_confirms = NULL, proto_regs = character(0), morph_hit_mask = NULL
) {
  n <- nrow(df); nc <- length(cand_idx)
  if (nc == 0L) {
    return(list(
      adaptive_radius_km = NA_real_, gate_mode = "empty", habitat_archetype = "Zonal_Matrix_Continuum",
      min_d_km = numeric(0), in_scale_free_zone = logical(0), is_spatial_disjunct = logical(0),
      corroborated_disjunct = logical(0), local_cluster_gatherings = integer(0),
      edaphic_z = numeric(0), lithic_z = numeric(0), hydro_z = numeric(0), clim_z = numeric(0),
      microhabitat_ok = logical(0), eco_envelope_ok = logical(0),
      eco_strict_ok = logical(0), lith_match_ok = logical(0),
      in_anchor_county = logical(0), in_anchor_state = logical(0),
      in_anchor_l4 = logical(0), in_anchor_l3 = logical(0), spatial_status = character(0)
    ))
  }
  lat_v <- .rec_num(df, c("decimalLatitude", "latitude"), n)
  lon_v <- .rec_num(df, c("decimalLongitude", "longitude"), n)
  is_cent <- .rec_bool(df, "is_centroid_or_inst_coord", n)
  geo_ok <- is.finite(lat_v) & is.finite(lon_v) & abs(lat_v) <= 90.0 & abs(lon_v) <= 180.0 &
    !(abs(lat_v) < 1e-4 & abs(lon_v) < 1e-4) & !is_cent
  exs_v <- .rec_chr(df, c("exsiccatae_key", "catalogNumber"), n)
  exs_v[!nzchar(exs_v)] <- paste0("R", which(!nzchar(exs_v)))
  l4_v <- .rec_norm_reg(.rec_chr(df, c("epa_l4_code", "epa_l4_name", "ecoregion_l4"), n))
  l3_v <- extract_epa_l3_province_r(df, l4_v)
  lith_v <- .rec_norm_lith(df, n)
  st_v <- .rec_norm_state(.rec_chr(df, c("stateProvince"), n))
  ck_v <- .rec_county_key(.rec_chr(df, c("stateProvince"), n), .rec_chr(df, c("county"), n))

  anc_geo <- anchor_idx[geo_ok[anchor_idx]]
  u_anc <- integer(0)
  if (length(anc_geo) > 0L) {
    gk_a <- paste0(exs_v[anc_geo], "|", round(lat_v[anc_geo], 4), "|", round(lon_v[anc_geo], 4))
    u_anc <- anc_geo[!duplicated(gk_a)]
  }
  n_u_anc <- length(u_anc)
  anc_l4 <- unique(c(l4_v[anchor_idx][nzchar(l4_v[anchor_idx])], .rec_norm_reg(proto_regs)[nzchar(.rec_norm_reg(proto_regs)) & !any(nzchar(l4_v[anchor_idx]))]))
  anc_l3 <- unique(c(l3_v[anchor_idx][nzchar(l3_v[anchor_idx])], sub("^([0-9]+).*$", "\\1", anc_l4[grepl("^[0-9]+", anc_l4)])))
  anc_l3 <- anc_l3[nzchar(anc_l3)]
  anc_sts <- unique(st_v[anchor_idx][nzchar(st_v[anchor_idx])])
  anc_ctys <- unique(ck_v[anchor_idx][nzchar(ck_v[anchor_idx])])
  anc_lith_raw <- lith_v[anchor_idx][nzchar(lith_v[anchor_idx])]
  anc_liths <- unique(anc_lith_raw)
  is_az_anc <- .rec_bool(df, "is_azonal_lithology", n)[anchor_idx]

  gis_flags <- compute_gis_point_microhabitat_flags_r(df, lith_v)
  archetype <- infer_gis_habitat_archetype_r(df, anchor_idx, geo_ok, gis_flags)
  lith_specialist <- (archetype != "Riparian_Hydro_Corridor") && (length(anc_lith_raw) >= 1L) && (
    (max(table(anc_lith_raw)) / length(anc_lith_raw) >= 0.75) || (mean(is_az_anc) >= 0.50)
  )

  in_anc_l4 <- nzchar(l4_v[cand_idx]) & (l4_v[cand_idx] %in% anc_l4)
  in_anc_l3 <- nzchar(l3_v[cand_idx]) & (l3_v[cand_idx] %in% anc_l3)
  in_anc_st <- nzchar(st_v[cand_idx]) & (st_v[cand_idx] %in% anc_sts)
  in_anc_cty <- nzchar(ck_v[cand_idx]) & (ck_v[cand_idx] %in% anc_ctys)
  lith_ok <- if (archetype == "Riparian_Hydro_Corridor") {
    rep(TRUE, nc)
  } else if (lith_specialist && length(anc_liths) > 0L) {
    (!nzchar(lith_v[cand_idx]) & (in_anc_cty | gis_flags$is_az_buf[cand_idx])) | (lith_v[cand_idx] %in% anc_liths)
  } else if (length(anc_liths) > 0L) {
    !nzchar(lith_v[cand_idx]) | (lith_v[cand_idx] %in% anc_liths)
  } else rep(TRUE, nc)

  sub_g <- compute_gis_subaxis_gates_r(
    df, anchor_idx, cand_idx, archetype, gis_flags, lith_ok,
    in_anc_cty, in_anc_l4, in_anc_l3, .rec_robust_env_z
  )
  ed_z <- sub_g$edaphic_z; cl_z <- sub_g$clim_z
  eco_strict_ok <- sub_g$eco_strict_ok; eco_disj_ok <- sub_g$eco_disj_ok; eco_env_ok <- sub_g$eco_envelope_ok

  min_d_km <- rep(NA_real_, nc); nn_anc_idx <- rep(NA_integer_, nc)
  cand_geo_loc <- which(geo_ok[cand_idx])
  if (n_u_anc > 0L && length(cand_geo_loc) > 0L) {
    ci_g <- cand_idx[cand_geo_loc]
    D_ca <- .rec_hav_mat(lat_v[ci_g], lon_v[ci_g], lat_v[u_anc], lon_v[u_anc])
    min_d_km[cand_geo_loc] <- apply(D_ca, 1L, min)
    nn_anc_idx[cand_geo_loc] <- apply(D_ca, 1L, which.min)
  }

  in_zone <- rep(FALSE, nc); is_disj <- rep(FALSE, nc)
  adaptive_r_km <- NA_real_; mst_med_km <- NA_real_
  gate_mode <- if (n_u_anc >= as.integer(min_n_spatial)) "scale_free_mst_rjk" else "fine_polygon_envelope"

  if (n_u_anc >= as.integer(min_n_spatial)) {
    D_aa <- .rec_hav_mat(lat_v[u_anc], lon_v[u_anc], lat_v[u_anc], lon_v[u_anc])
    mst <- .rec_prim_mst(D_aa)
    diag(D_aa) <- Inf
    nn_anc <- apply(D_aa, 1L, min)
    q_nn <- stats::quantile(nn_anc, probs = c(0.25, 0.50, 0.75), na.rm = TRUE, names = FALSE)
    iqr_nn <- q_nn[3L] - q_nn[1L]
    w_fin <- sort(mst$w[is.finite(mst$w)])
    mst_med_km <- stats::median(w_fin, na.rm = TRUE)
    q_w <- stats::quantile(w_fin, probs = c(0.25, 0.75), na.rm = TRUE, names = FALSE)
    iqr_w <- q_w[2L] - q_w[1L]
    adaptive_r_km <- if (is.finite(iqr_w) && iqr_w > 0) min(max(w_fin), q_w[2L] + 1.5 * iqr_w) else max(w_fin)
    nn_fence <- if (is.finite(iqr_nn) && iqr_nn > 0) (q_nn[3L] + 3.0 * iqr_nn) else max(nn_anc)
    for (k in cand_geo_loc) {
      dk <- min_d_km[k]
      w_loc <- .rec_zahn_local_w(nn_anc_idx[k], mst$u, mst$v, mst$w, max_depth = 2L)
      if (length(w_loc) < 2L) w_loc <- w_fin
      mu_l <- mean(w_loc); sd_l <- stats::sd(w_loc); if (!is.finite(sd_l)) sd_l <- 0.0
      zahn_hit <- (dk > (mu_l + zahn_k * sd_l)) && (dk > (min_zahn_ratio * max(mu_l, 1e-6)))
      rjk_hit <- (dk > nn_fence) || .rec_rjk_exceeds(nn_anc, dk)
      in_zone[k] <- !zahn_hit && !rjk_hit && (dk <= adaptive_r_km)
      is_disj[k] <- !in_zone[k]
    }
  } else {
    for (k in cand_geo_loc) {
      has_l4_both <- length(anc_l4) > 0L && nzchar(l4_v[cand_idx[k]])
      poly_hit <- if (has_l4_both) (isTRUE(in_anc_l4[k]) && isTRUE(lith_ok[k])) else (isTRUE(in_anc_cty[k]) && isTRUE(lith_ok[k]))
      in_zone[k] <- poly_hit && isTRUE(eco_strict_ok[k])
      is_disj[k] <- !in_zone[k]
    }
  }

  # Two-tier EPA Level IV / Level III province stepping-stone gate for azonal outcrop, riparian, & seep specialists
  in_l4_arch <- rep(FALSE, nc); in_l3_step <- rep(FALSE, nc)
  if (archetype != "Zonal_Matrix_Continuum" && length(cand_geo_loc) > 0L) {
    for (k in cand_geo_loc) {
      if (!is_disj[k]) next
      cl_ok_l4 <- !is.finite(cl_z[k]) || (cl_z[k] <= 1.85)
      cl_ok_l3 <- !is.finite(cl_z[k]) || (cl_z[k] <= 2.25)
      if (isTRUE(in_anc_l4[k]) && isTRUE(eco_strict_ok[k]) && cl_ok_l4) {
        in_l4_arch[k] <- TRUE; is_disj[k] <- FALSE
      } else if (isTRUE(in_anc_l3[k]) && !isTRUE(in_anc_l4[k]) && isTRUE(eco_env_ok[k]) && cl_ok_l3) {
        in_l3_step[k] <- TRUE
      }
    }
  }

  # Ungeoreferenced / county-centroid sheets: strictly split by exact anchor county membership
  non_geo_loc <- which(!geo_ok[cand_idx])
  if (length(non_geo_loc) > 0L) {
    in_zone[non_geo_loc] <- in_anc_cty[non_geo_loc]
    is_disj[non_geo_loc] <- !in_anc_cty[non_geo_loc]
  }

  loc_gath <- rep(0L, nc)
  g1_ok <- if (!is.null(geno_g1_confirms) && length(geno_g1_confirms) == nc) as.logical(geno_g1_confirms) else rep(FALSE, nc)
  m_hit <- if (!is.null(morph_hit_mask) && length(morph_hit_mask) == nc) as.logical(morph_hit_mask) else rep(TRUE, nc)
  corr_disj <- rep(FALSE, nc)
  if (any(is_disj[cand_geo_loc])) {
    cl_rad <- if (is.finite(mst_med_km) && mst_med_km > 0) mst_med_km else .rec_empirical_fallback_cluster_km(lat_v, lon_v, geo_ok, l4_v, anc_l4, anchor_idx)
    pos_geo_loc <- cand_geo_loc[m_hit[cand_geo_loc] & is_disj[cand_geo_loc] & eco_disj_ok[cand_geo_loc]]
    if (length(pos_geo_loc) > 0L && is.finite(cl_rad) && cl_rad > 0) {
      ci_g <- cand_idx[pos_geo_loc]
      D_cc <- .rec_hav_mat(lat_v[ci_g], lon_v[ci_g], lat_v[ci_g], lon_v[ci_g])
      gk_c <- paste0(exs_v[ci_g], "|", round(lat_v[ci_g], 3), "|", round(lon_v[ci_g], 3))
      for (pos_i in seq_along(pos_geo_loc)) {
        k <- pos_geo_loc[pos_i]
        nb <- which(D_cc[pos_i, ] <= cl_rad)
        loc_gath[k] <- length(unique(gk_c[nb]))
        corr_disj[k] <- (loc_gath[k] >= as.integer(min_cluster_gatherings))
      }
    }
    for (k in cand_geo_loc[is_disj[cand_geo_loc]]) {
      if (isTRUE(eco_strict_ok[k]) && isTRUE(g1_ok[k])) corr_disj[k] <- TRUE
    }
  }

  l4_arch_lbl <- if (archetype == "Riparian_Hydro_Corridor") "Within_L4_Riparian_Corridor" else "Within_L4_Habitat_Archipelago"
  sp_stat <- ifelse(
    !geo_ok[cand_idx],
    ifelse(in_anc_cty, "Ungeoreferenced_Anchor_County", "Ungeoreferenced_Outside_Anchor_County"),
    ifelse(in_l4_arch, l4_arch_lbl,
      ifelse(!is_disj, "Within_Scale_Free_Envelope",
        ifelse(in_l3_step, "Within_L3_Habitat_Stepping_Stone",
          ifelse(corr_disj, "Corroborated_Disjunct_Deme", "Uncorroborated_Spatial_Disjunction"))))
  )

  list(
    adaptive_radius_km = round(adaptive_r_km, 2), gate_mode = gate_mode, habitat_archetype = archetype,
    min_d_km = round(min_d_km, 2), in_scale_free_zone = in_zone | in_l4_arch, is_spatial_disjunct = is_disj,
    corroborated_disjunct = corr_disj, local_cluster_gatherings = loc_gath,
    edaphic_z = round(ed_z, 3), lithic_z = round(sub_g$lithic_z, 3), hydro_z = round(sub_g$hydro_z, 3),
    clim_z = round(cl_z, 3), microhabitat_ok = sub_g$microhabitat_ok,
    eco_envelope_ok = eco_env_ok, eco_strict_ok = eco_strict_ok, lith_match_ok = lith_ok,
    in_anchor_county = in_anc_cty, in_anchor_state = in_anc_st,
    in_anchor_l4 = in_anc_l4, in_anchor_l3 = in_anc_l3, spatial_status = sp_stat
  )
}

is_zahn_rjk_allopatric_group_r <- function(
  lat_v, lon_v, geo_ok, grp_idx, ext_idx,
  zahn_k = 2.0, min_zahn_ratio = 2.0, min_gap_floor_km = 15.0
) {
  gg <- grp_idx[geo_ok[grp_idx]]
  ee <- setdiff(ext_idx[geo_ok[ext_idx]], gg)
  if (length(gg) < 1L || length(ee) < 4L) {
    return(list(is_allopatric = FALSE, bridge_km = NA_real_, zahn_ratio = NA_real_, rjk_break = FALSE))
  }
  u_g <- gg[!duplicated(paste0(round(lat_v[gg], 3), "|", round(lon_v[gg], 3)))]
  u_e <- ee[!duplicated(paste0(round(lat_v[ee], 3), "|", round(lon_v[ee], 3)))]
  if (length(u_g) < 1L || length(u_e) < 4L) {
    return(list(is_allopatric = FALSE, bridge_km = NA_real_, zahn_ratio = NA_real_, rjk_break = FALSE))
  }
  # Cap exterior points deterministically to the 200 nearest regional parent localities so distant Boreal edges never mask local disjunctions
  if (length(u_e) > 200L) {
    D_ge0 <- .rec_hav_mat(lat_v[u_g], lon_v[u_g], lat_v[u_e], lon_v[u_e])
    d_to_g <- apply(D_ge0, 2L, min)
    u_e <- u_e[order(d_to_g)[seq_len(200L)]]
  }
  pool_u <- c(u_g, u_e)
  n_g <- length(u_g); n_tot <- length(pool_u)
  D_all <- .rec_hav_mat(lat_v[pool_u], lon_v[pool_u], lat_v[pool_u], lon_v[pool_u])
  mst <- .rec_prim_mst(D_all)
  w_all <- mst$w
  if (length(w_all) < 4L) {
    return(list(is_allopatric = FALSE, bridge_km = NA_real_, zahn_ratio = NA_real_, rjk_break = FALSE))
  }
  # Detect scale-free Zahn (1971) + leave-one-out Reverse-Jackknife MST disjunction edges
  q_all <- as.numeric(stats::quantile(w_all, probs = c(0.25, 0.75, 0.90), na.rm = TRUE, names = FALSE))
  tukey_ext <- q_all[2L] + 3.0 * max(q_all[2L] - q_all[1L], 1e-3)
  is_cut <- rep(FALSE, length(w_all))
  for (ei in seq_along(w_all)) {
    we <- w_all[ei]
    if (!is.finite(we) || we < as.numeric(min_gap_floor_km) || we <= q_all[3L] || we <= tukey_ext) next
    w_bg <- sort(w_all[is.finite(w_all) & w_all < we])
    if (length(w_bg) < 3L) next
    bg_gaps <- diff(w_bg)
    t_crit <- 0.95 * sqrt(as.numeric(length(w_bg) + 1L)) + 0.2
    rjk_thr <- mean(bg_gaps) + t_crit * max(stats::sd(bg_gaps), 1e-3)
    if ((we - max(w_bg)) <= rjk_thr) next
    # Local depth-2 MST neighborhood excluding edge ei on the larger/main-side endpoint
    sub_u <- mst$u[-ei]; sub_v <- mst$v[-ei]; sub_w <- mst$w[-ei]
    wl_u <- .rec_zahn_local_w(mst$u[ei], sub_u, sub_v, sub_w, max_depth = 2L)
    wl_v <- .rec_zahn_local_w(mst$v[ei], sub_u, sub_v, sub_w, max_depth = 2L)
    w_loc <- if (length(wl_u) >= length(wl_v) && length(wl_u) >= 2L) wl_u else if (length(wl_v) >= 2L) wl_v else w_bg
    mu_l <- mean(w_loc); sd_l <- stats::sd(w_loc); if (!is.finite(sd_l)) sd_l <- 0.0
    if ((we > (mu_l + as.numeric(zahn_k) * sd_l)) && ((we / max(mu_l, 1e-3)) >= as.numeric(min_zahn_ratio))) {
      is_cut[ei] <- TRUE
    }
  }
  if (!any(is_cut)) {
    return(list(is_allopatric = FALSE, bridge_km = min(D_all[seq_len(n_g), (n_g + 1L):n_tot]), zahn_ratio = 0.0, rjk_break = FALSE))
  }
  # Connected components of pooled MST after severing Zahn+RJK disjunction edges
  comp_id <- rep(0L, n_tot); cur_c <- 0L
  keep_e <- which(!is_cut)
  for (s in seq_len(n_tot)) {
    if (comp_id[s] != 0L) next
    cur_c <- cur_c + 1L; q <- s; comp_id[s] <- cur_c; hd <- 1L
    while (hd <= length(q)) {
      u <- q[hd]; hd <- hd + 1L
      nbs <- c(mst$v[keep_e][mst$u[keep_e] == u], mst$u[keep_e][mst$v[keep_e] == u])
      nbs <- nbs[comp_id[nbs] == 0L]
      if (length(nbs) > 0L) { comp_id[nbs] <- cur_c; q <- c(q, nbs) }
    }
  }
  c_tab <- table(comp_id)
  main_comp <- as.integer(names(c_tab)[which.max(c_tab)[1L]])
  grp_comps <- unique(comp_id[seq_len(n_g)])
  is_allo <- (c_tab[as.character(main_comp)] >= 4L) && !(main_comp %in% grp_comps)
  cut_w <- max(w_all[is_cut])
  list(is_allopatric = isTRUE(is_allo), bridge_km = round(cut_w, 2), zahn_ratio = round(cut_w / max(mean(w_all[!is_cut]), 1e-3), 3), rjk_break = TRUE)
}

classify_anchor_counties_allopatry_r <- function(df, anchor_idx, parent_idx, rival_idx = integer(0)) {
  n <- nrow(df)
  lat_v <- .rec_num(df, c("decimalLatitude", "latitude"), n)
  lon_v <- .rec_num(df, c("decimalLongitude", "longitude"), n)
  is_cent <- .rec_bool(df, "is_centroid_or_inst_coord", n)
  geo_ok <- is.finite(lat_v) & is.finite(lon_v) & abs(lat_v) <= 90.0 & abs(lon_v) <= 180.0 &
    !(abs(lat_v) < 1e-4 & abs(lon_v) < 1e-4) & !is_cent
  ck_v <- .rec_county_key(.rec_chr(df, c("stateProvince"), n), .rec_chr(df, c("county"), n))
  anc_ctys <- unique(ck_v[anchor_idx][nzchar(ck_v[anchor_idx])])
  rival_ctys <- if (length(rival_idx) > 0L) unique(ck_v[rival_idx][nzchar(ck_v[rival_idx])]) else character(0)
  out_flags <- stats::setNames(rep(FALSE, length(anc_ctys)), anc_ctys)
  if (length(anc_ctys) == 0L) return(out_flags)
  ext_pool <- setdiff(parent_idx, anchor_idx)
  for (ck in anc_ctys) {
    if (ck %in% rival_ctys) next
    grp_ck <- intersect(anchor_idx, which(ck_v == ck))
    if (!any(geo_ok[grp_ck])) grp_ck <- anchor_idx
    res_ck <- is_zahn_rjk_allopatric_group_r(lat_v, lon_v, geo_ok, grp_ck, ext_pool)
    out_flags[ck] <- isTRUE(res_ck$is_allopatric)
  }
  out_flags
}
