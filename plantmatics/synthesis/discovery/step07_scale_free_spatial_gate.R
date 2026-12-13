if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/synthesis/discovery/step07_scale_free_spatial_gate.R
# Objective Scale-Free Spatial & Ecological Disjunction Gate shared by Stage 6B
# PU partitioning (`step07_infraspecific_pu_utils.R`) and Phase C3 follow-up
# voucher recruitment (`step07_followup_voucher_recruitment.R`).
# Replaces hardcoded distance buffers (such as 85 km) with:
#   - Zahn (1971) local depth-2 Prim MST edge discontinuity + Chapman (2005)
#     Reverse-Jackknife & Zizka et al. (2019) 5xIQR/5xMAD spacing (N >= 5)
#   - Shared EPA Level IV / Resolve ecoregion + rhizosphere & climatic robust-Z
#     envelope fallback for narrow endemics (N < 5 unique anchor gatherings)
#   - Corroboration gate (>= 3 local gatherings OR matching niche + direct G1 DNA)
# Pure POSIX ERE compliant (zero Perl escapes).
# ==============================================================================

if (!exists("clean_nonempty_chr_r", mode = "function") && file.exists("plantmatics/core/r_bridge/db_r_common_utils.R")) {
  source("plantmatics/core/r_bridge/db_r_common_utils.R")
}

.REC_EDAPH_COLS <- c(
  "fine_soil_ph", "fine_soil_sand", "fine_soil_clay", "fine_bedrock_depth_cm",
  "fine_rock_outcrop_prob", "lithic_outcrop_index", "log_dtb_abs_cm",
  "soil_ca_mg_molar_ratio", "soil_ultramafic_ni_cr_index", "topo_tri_500m"
)
.REC_CLIM_COLS <- c("bio1_temp_mean", "bio4_temp_seasonality", "bio12_precip_annual", "bio15_precip_seasonality", "elevation_m")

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
  for (cl in cols) if (cl %in% names(df)) return(.rec_nz(df[[cl]]))
  rep("", n)
}
.rec_norm_reg <- function(x) {
  s <- gsub("^_+|_+$", "", gsub("[^a-z0-9]+", "_", tolower(.rec_nz(x))))
  s[s %in% c("", "unassigned", "unknown", "unknown_ecoregion", "other_us", "unassigned_na")] <- ""
  s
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
  if (nf < 4L || !is.finite(test_val) || test_val <= max(fin)) return(FALSE)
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
  if (length(use_c) == 0L || length(anchor_idx) < 2L || n_out == 0L) return(rep(NA_real_, n_out))
  z_list <- list()
  for (cl in use_c) {
    v_all <- suppressWarnings(as.numeric(df[[cl]])); v_all <- v_all[is.finite(v_all)]
    va <- suppressWarnings(as.numeric(df[[cl]][anchor_idx])); va <- va[is.finite(va)]
    if (length(va) < 2L || length(v_all) < 3L) next
    med_a <- stats::median(va)
    sc_coh <- max(1.4826 * stats::mad(v_all, constant = 1.0), stats::sd(v_all), 0.1, na.rm = TRUE)
    sc_anc <- max(1.4826 * stats::mad(va, constant = 1.0), stats::sd(va), 0.0, na.rm = TRUE)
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

compute_scale_free_spatial_eco_gate_r <- function(
  df, anchor_idx, cand_idx,
  min_n_spatial = 5L, zahn_k = 2.0, min_zahn_ratio = 2.5, min_cluster_gatherings = 3L,
  geno_g1_confirms = NULL, proto_regs = character(0), morph_hit_mask = NULL
) {
  n <- nrow(df); nc <- length(cand_idx)
  if (nc == 0L) {
    return(list(
      adaptive_radius_km = NA_real_, gate_mode = "empty", min_d_km = numeric(0),
      in_scale_free_zone = logical(0), is_spatial_disjunct = logical(0),
      corroborated_disjunct = logical(0), local_cluster_gatherings = integer(0),
      edaphic_z = numeric(0), clim_z = numeric(0), eco_envelope_ok = logical(0),
      spatial_status = character(0)
    ))
  }
  lat_v <- .rec_num(df, c("decimalLatitude", "latitude"), n)
  lon_v <- .rec_num(df, c("decimalLongitude", "longitude"), n)
  is_cent <- .rec_bool(df, "is_centroid_or_inst_coord", n)
  geo_ok <- is.finite(lat_v) & is.finite(lon_v) & abs(lat_v) <= 90.0 & abs(lon_v) <= 180.0 &
    !(abs(lat_v) < 1e-4 & abs(lon_v) < 1e-4) & !is_cent
  exs_v <- .rec_chr(df, c("exsiccatae_key", "catalogNumber"), n)
  exs_v[!nzchar(exs_v)] <- paste0("R", which(!nzchar(exs_v)))
  reg_v <- .rec_norm_reg(.rec_chr(df, c("epa_l4_name", "regional_group"), n))
  eco_v <- tolower(.rec_chr(df, c("ecotype_regime", "sgmc_lithology"), n))

  anc_geo <- anchor_idx[geo_ok[anchor_idx]]
  u_anc <- integer(0)
  if (length(anc_geo) > 0L) {
    gk_a <- paste0(exs_v[anc_geo], "|", round(lat_v[anc_geo], 4), "|", round(lon_v[anc_geo], 4))
    u_anc <- anc_geo[!duplicated(gk_a)]
  }
  n_u_anc <- length(u_anc)
  anc_regs <- unique(c(.rec_norm_reg(proto_regs), reg_v[anchor_idx][nzchar(reg_v[anchor_idx])]))
  anc_ecos <- unique(eco_v[anchor_idx][nzchar(eco_v[anchor_idx])])

  ed_z <- .rec_robust_env_z(df, anchor_idx, cand_idx, .REC_EDAPH_COLS)
  cl_z <- .rec_robust_env_z(df, anchor_idx, cand_idx, .REC_CLIM_COLS)
  ed_ok <- !is.finite(ed_z) | (ed_z <= 2.5)
  cl_ok <- !is.finite(cl_z) | (cl_z <= 2.5)
  eco_stratum_ok <- if (length(anc_ecos) > 0L) (!nzchar(eco_v[cand_idx]) | (eco_v[cand_idx] %in% anc_ecos)) else rep(TRUE, nc)
  eco_env_ok <- (ed_ok & cl_ok & eco_stratum_ok) & (is.finite(ed_z) | is.finite(cl_z) | (nzchar(reg_v[cand_idx]) & reg_v[cand_idx] %in% anc_regs))
  in_anc_reg <- nzchar(reg_v[cand_idx]) & (reg_v[cand_idx] %in% anc_regs)

  min_d_km <- rep(NA_real_, nc); nn_anc_idx <- rep(NA_integer_, nc)
  cand_geo_loc <- which(geo_ok[cand_idx])
  if (n_u_anc > 0L && length(cand_geo_loc) > 0L) {
    ci_g <- cand_idx[cand_geo_loc]
    D_ca <- .rec_hav_mat(lat_v[ci_g], lon_v[ci_g], lat_v[u_anc], lon_v[u_anc])
    min_d_km[cand_geo_loc] <- apply(D_ca, 1L, min)
    nn_anc_idx[cand_geo_loc] <- apply(D_ca, 1L, which.min)
  }

  is_disj <- rep(FALSE, nc); in_zone <- in_anc_reg
  adaptive_r_km <- NA_real_
  gate_mode <- if (n_u_anc >= as.integer(min_n_spatial)) "scale_free_mst_rjk" else "ecoregion_substrate_envelope"

  if (n_u_anc >= as.integer(min_n_spatial)) {
    D_aa <- .rec_hav_mat(lat_v[u_anc], lon_v[u_anc], lat_v[u_anc], lon_v[u_anc])
    mst <- .rec_prim_mst(D_aa)
    diag(D_aa) <- Inf
    nn_anc <- apply(D_aa, 1L, min)
    q_nn <- stats::quantile(nn_anc, probs = c(0.25, 0.50, 0.75), na.rm = TRUE, names = FALSE)
    iqr_nn <- q_nn[3L] - q_nn[1L]
    mad_nn <- 1.4826 * stats::mad(nn_anc, constant = 1.0, na.rm = TRUE)
    mu_mst <- mean(mst$w); sd_mst <- stats::sd(mst$w); if (!is.finite(sd_mst)) sd_mst <- 0.0
    zizka_thr <- max(q_nn[3L] + 5.0 * max(iqr_nn, 1.0), q_nn[2L] + 5.0 * max(mad_nn, 1.0))
    adaptive_r_km <- max(10.0, min(max(mu_mst + zahn_k * sd_mst, q_nn[3L] + 3.0 * max(iqr_nn, mad_nn, 2.5)), max(3.0 * max(mst$w), 25.0)))
    for (k in cand_geo_loc) {
      dk <- min_d_km[k]
      w_loc <- .rec_zahn_local_w(nn_anc_idx[k], mst$u, mst$v, mst$w, max_depth = 2L)
      if (length(w_loc) < 2L) w_loc <- mst$w
      mu_l <- mean(w_loc); sd_l <- stats::sd(w_loc); if (!is.finite(sd_l)) sd_l <- 0.0
      zahn_hit <- (dk > (mu_l + zahn_k * sd_l)) && ((dk / max(mu_l, 1.0)) >= min_zahn_ratio)
      zizka_hit <- (dk > zizka_thr) || .rec_rjk_exceeds(nn_anc, dk)
      in_zone[k] <- in_anc_reg[k] || (dk <= adaptive_r_km)
      is_disj[k] <- (zahn_hit || zizka_hit) && !in_zone[k]
    }
  } else {
    for (k in cand_geo_loc) {
      in_zone[k] <- in_anc_reg[k] || isTRUE(eco_env_ok[k])
      is_disj[k] <- !in_zone[k]
    }
  }

  loc_gath <- rep(0L, nc)
  g1_ok <- if (!is.null(geno_g1_confirms) && length(geno_g1_confirms) == nc) as.logical(geno_g1_confirms) else rep(FALSE, nc)
  m_hit <- if (!is.null(morph_hit_mask) && length(morph_hit_mask) == nc) as.logical(morph_hit_mask) else rep(TRUE, nc)
  corr_disj <- rep(FALSE, nc)
  if (any(is_disj) && length(cand_geo_loc) > 0L) {
    cl_rad <- if (is.finite(adaptive_r_km)) max(15.0, min(adaptive_r_km, 75.0)) else 35.0
    pos_geo_loc <- cand_geo_loc[m_hit[cand_geo_loc]]
    if (length(pos_geo_loc) > 0L) {
      ci_g <- cand_idx[pos_geo_loc]
      D_cc <- .rec_hav_mat(lat_v[ci_g], lon_v[ci_g], lat_v[ci_g], lon_v[ci_g])
      gk_c <- paste0(exs_v[ci_g], "|", round(lat_v[ci_g], 3), "|", round(lon_v[ci_g], 3))
      for (pos_i in seq_along(pos_geo_loc)) {
        k <- pos_geo_loc[pos_i]
        if (!is_disj[k]) next
        nb <- which(D_cc[pos_i, ] <= cl_rad)
        loc_gath[k] <- length(unique(gk_c[nb]))
        corr_disj[k] <- (loc_gath[k] >= as.integer(min_cluster_gatherings)) || (isTRUE(eco_env_ok[k]) && isTRUE(g1_ok[k]))
      }
    }
    for (k in cand_geo_loc[is_disj[cand_geo_loc] & !m_hit[cand_geo_loc]]) {
      corr_disj[k] <- isTRUE(eco_env_ok[k]) && isTRUE(g1_ok[k])
    }
  }

  sp_stat <- ifelse(!geo_ok[cand_idx], "Ungeoreferenced_County_Only",
             ifelse(!is_disj, "Within_Scale_Free_Envelope",
             ifelse(corr_disj, "Corroborated_Disjunct_Deme", "Uncorroborated_Spatial_Disjunction")))

  list(
    adaptive_radius_km = round(adaptive_r_km, 2), gate_mode = gate_mode, min_d_km = round(min_d_km, 2),
    in_scale_free_zone = in_zone, is_spatial_disjunct = is_disj, corroborated_disjunct = corr_disj,
    local_cluster_gatherings = loc_gath, edaphic_z = round(ed_z, 3), clim_z = round(cl_z, 3),
    eco_envelope_ok = eco_env_ok, spatial_status = sp_stat
  )
}
