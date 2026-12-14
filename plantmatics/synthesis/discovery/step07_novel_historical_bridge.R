if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/synthesis/discovery/step07_novel_historical_bridge.R
# Phase C2 Scale-Free Gabriel Graph (Gabriel & Sokal 1969) Seeded Co-Deme
# Consolidation + Zahn (1971) / Chapman (2005) Reverse-Jackknife Allopatry +
# Bidirectional ICN Art. 11.2 Historical Synonym Priority Matcher.
# Pure POSIX ERE compliant (zero Perl escapes). Zero fixed km magic cutoffs.
# ==============================================================================

if (!exists("is_zahn_rjk_allopatric_group_r", mode = "function") && file.exists("plantmatics/synthesis/discovery/step07_scale_free_spatial_gate.R")) {
  source("plantmatics/synthesis/discovery/step07_scale_free_spatial_gate.R")
}
if (!exists("impute_locus_classicus_hopkins_doy_r", mode = "function") && file.exists("plantmatics/synthesis/discovery/step07_infraspecific_unify_utils.R")) {
  source("plantmatics/synthesis/discovery/step07_infraspecific_unify_utils.R")
}

.nhb_nz <- function(x) {
  s <- trimws(as.character(x)); s[is.na(s) | toupper(s) %in% c("NA", "NAN", "NONE", "NULL")] <- ""; s
}
.nhb_norm_st <- function(x) {
  s <- gsub("[[:space:]]+", " ", tolower(.nhb_nz(x)))
  st_map <- c(al="alabama", ak="alaska", az="arizona", ar="arkansas", ca="california", co="colorado", ct="connecticut",
    de="delaware", fl="florida", ga="georgia", id="idaho", il="illinois", `in`="indiana", ia="iowa", ks="kansas",
    ky="kentucky", la="louisiana", me="maine", md="maryland", ma="massachusetts", mi="michigan", mn="minnesota",
    ms="mississippi", mo="missouri", mt="montana", ne="nebraska", nv="nevada", nh="new hampshire", nj="new jersey",
    nm="new mexico", ny="new york", nc="north carolina", nd="north dakota", oh="ohio", ok="oklahoma", or="oregon",
    pa="pennsylvania", ri="rhode island", sc="south carolina", sd="south dakota", tn="tennessee", tx="texas",
    ut="utah", vt="vermont", va="virginia", wa="washington", wv="west virginia", wi="wisconsin", wy="wyoming",
    qc="quebec", on="ontario", ns="nova scotia", nb="new brunswick", nl="newfoundland and labrador", mb="manitoba")
  hit <- s %in% names(st_map); s[hit] <- unname(st_map[s[hit]]); s
}
.nhb_norm_cty <- function(x) {
  s <- gsub("[[:space:]]+(county|parish|borough|municipality|co[.]?)$", "", tolower(.nhb_nz(x)))
  s <- gsub("[^a-z0-9]+", " ", s)
  gsub("^[[:space:]]+|[[:space:]]+$", "", gsub("[[:space:]]+", " ", s))
}
.nhb_norm_reg <- function(x) {
  s <- gsub("^_+|_+$", "", gsub("[^a-z0-9]+", "_", tolower(.nhb_nz(x))))
  s[s %in% c("", "unassigned", "unknown", "unknown_ecoregion", "other_us", "unassigned_na")] <- ""; s
}
.nhb_is_numbered_exs <- function(x) {
  s <- tolower(.nhb_nz(x))
  nzchar(s) & grepl("[0-9]", s) & !grepl("_sn($|_)", s) & (s != "s.n.")
}

.nhb_compute_gabriel_adj <- function(D_km) {
  m <- nrow(D_km)
  adj <- matrix(FALSE, m, m)
  if (m < 2L) return(adj)
  D2 <- D_km^2
  diag(D2) <- Inf
  for (i in seq_len(m - 1L)) {
    for (j in (i + 1L):m) {
      d2_ij <- D2[i, j]
      if (!is.finite(d2_ij)) next
      # Gabriel & Sokal (1969): closed diametral disk contains zero other sampled localities
      other_min <- if (m > 2L) min(D2[i, -c(i, j)] + D2[j, -c(i, j)], na.rm = TRUE) else Inf
      if (!is.finite(other_min) || other_min > d2_ij + 1e-9) {
        adj[i, j] <- TRUE; adj[j, i] <- TRUE
      }
    }
  }
  adj
}

.nhb_extract_std_mat <- function(df, ref_rows, cols) {
  use_c <- intersect(cols, names(df))
  if (length(use_c) == 0L || length(ref_rows) < 4L) return(NULL)
  M <- sapply(use_c, function(cl) suppressWarnings(as.numeric(df[[cl]])))
  if (is.null(dim(M))) M <- matrix(M, nrow = nrow(df), dimnames = list(NULL, use_c))
  ok_c <- apply(M[ref_rows, , drop = FALSE], 2L, function(v) sum(is.finite(v)) >= 5L && isTRUE(stats::sd(v[is.finite(v)]) > 1e-6))
  if (!any(ok_c)) return(NULL)
  M <- M[, ok_c, drop = FALSE]
  med <- apply(M[ref_rows, , drop = FALSE], 2L, stats::median, na.rm = TRUE)
  sc <- apply(M[ref_rows, , drop = FALSE], 2L, function(v) {
    vf <- v[is.finite(v)]
    max(1.4826 * stats::mad(vf, constant = 1.0), stats::sd(vf), 1e-4)
  })
  Z <- sweep(sweep(M, 2L, med, "-"), 2L, sc, "/")
  Z
}

.nhb_student_t_llr <- function(z_row, mu_q, nu = 8.0, tau2 = 1.0) {
  ok <- is.finite(z_row) & is.finite(mu_q)
  d <- sum(ok)
  if (d < 1L) return(NA_real_)
  dq <- sum(((z_row[ok] - mu_q[ok])^2) / tau2)
  dp <- sum(z_row[ok]^2)
  ll_q <- -0.5 * d * log(tau2) - 0.5 * (nu + d) * log1p(dq / nu)
  ll_p <- -0.5 * (nu + d) * log1p(dp / nu)
  ll_q - ll_p
}

.nhb_substrate_compatible_r <- function(df, idx, proto_sub) {
  ps <- tolower(.nhb_nz(proto_sub))
  if (!nzchar(ps) || length(idx) == 0L) return(TRUE)
  is_wet_proto <- grepl("alluvi|floodplain|river|bottomland|swamp|marsh|wetland|wet_meadow|fen|bog|riparian", ps)
  is_lith_proto <- grepl("granit|flatrock|serpentin|ultramafic|shale|barren|cliff|ledge|limestone|dolomite|gypsum", ps)
  if (!is_wet_proto && !is_lith_proto) return(TRUE)
  outcrop_v <- if ("is_rock_outcrop" %in% names(df)) (.rec_bool(df, "is_rock_outcrop", nrow(df))[idx]) else rep(FALSE, length(idx))
  outcrop_p <- if ("ssurgo_disk_outcrop_prob" %in% names(df)) suppressWarnings(as.numeric(df$ssurgo_disk_outcrop_prob[idx])) else rep(NA_real_, length(idx))
  wet_v <- if ("is_nwi_wetland" %in% names(df)) (.rec_bool(df, "is_nwi_wetland", nrow(df))[idx]) else rep(FALSE, length(idx))
  hyd_p <- if ("ssurgo_disk_hydric_prob" %in% names(df)) suppressWarnings(as.numeric(df$ssurgo_disk_hydric_prob[idx])) else rep(NA_real_, length(idx))
  lith_cls <- tolower(if ("sgmc_lithology_class" %in% names(df)) .nhb_nz(df$sgmc_lithology_class[idx]) else rep("", length(idx)))
  # Reject hard ecological contradictions only (never reject missing GIS data)
  if (is_wet_proto && !is_lith_proto) {
    hard_rock <- any(outcrop_v) || (any(is.finite(outcrop_p)) && stats::median(outcrop_p, na.rm = TRUE) >= 0.45)
    any_wet <- any(wet_v) || (any(is.finite(hyd_p)) && stats::median(hyd_p, na.rm = TRUE) >= 0.15) || any(grepl("unconsolidated|alluvi|coastal|sediment", lith_cls))
    if (hard_rock && !any_wet) return(FALSE)
  }
  if (is_lith_proto && !is_wet_proto) {
    pure_alluv <- any(grepl("alluvi|floodplain", lith_cls)) && !any(outcrop_v) && (!any(is.finite(outcrop_p)) || stats::median(outcrop_p, na.rm = TRUE) < 0.05)
    if (pure_alluv && any(wet_v)) return(FALSE)
  }
  TRUE
}

grow_gabriel_codeme_siblings_r <- function(
  df, seed_idx, ref_idx, target_parent, vhc_df = NULL, matched_cid = ""
) {
  n <- nrow(df)
  empty_res <- list(
    aug_idx = seed_idx, sibling_idx = integer(0), ref_idx_clean = ref_idx,
    is_allopatric_pocket = FALSE, n_gabriel_edges = 0L
  )
  if (!nzchar(target_parent) || length(seed_idx) == 0L || length(ref_idx) < 4L) return(empty_res)
  sp_all <- .nhb_nz(df$species_standardized)
  cat_v <- .nhb_nz(df$catalogNumber)
  sub_v <- if ("taxonomic_treatment_subtype" %in% names(df)) .nhb_nz(df$taxonomic_treatment_subtype) else rep("", n)
  cda_v <- if ("cda_predicted_taxon" %in% names(df)) .nhb_nz(df$cda_predicted_taxon) else rep("", n)
  cda_p <- if ("cda_posterior_prob" %in% names(df)) suppressWarnings(as.numeric(df$cda_posterior_prob)) else rep(NA_real_, n)
  hgb_v <- if ("pf_hgb_predicted_taxon" %in% names(df)) .nhb_nz(df$pf_hgb_predicted_taxon) else rep("", n)
  lda_v <- if ("pf_lda_predicted_taxon" %in% names(df)) .nhb_nz(df$pf_lda_predicted_taxon) else rep("", n)
  bf_v <- if ("bf_prior_free_vs_given" %in% names(df)) suppressWarnings(as.numeric(df$bf_prior_free_vs_given)) else rep(NA_real_, n)
  cross_sp_veto <- (sub_v %in% c("Misidentification_Reassign", "Misidentification_Severe", "Misidentification_Exclude_Ambiguous", "Mixed_Herbarium_Mount_Quarantine")) |
    (nzchar(hgb_v) & nzchar(lda_v) & (hgb_v == lda_v) & (hgb_v != target_parent) & (is.na(bf_v) | bf_v >= 4.0)) |
    (nzchar(cda_v) & (cda_v != target_parent) & !grepl("^(Morphotype_K|Ecotype_)", cda_v) & is.finite(cda_p) & (cda_p >= 0.65) & (is.na(bf_v) | bf_v >= 4.0))
  veto_cats <- unique(cat_v[cross_sp_veto & nzchar(cat_v)])
  par_idx <- ref_idx[sp_all[ref_idx] == target_parent & !cross_sp_veto[ref_idx] & !(cat_v[ref_idx] %in% veto_cats)]
  if (length(par_idx) < 2L) return(empty_res)

  lat_v <- .rec_num(df, c("decimalLatitude", "latitude"), n)
  lon_v <- .rec_num(df, c("decimalLongitude", "longitude"), n)
  is_cent <- .rec_bool(df, "is_centroid_or_inst_coord", n)
  geo_ok <- is.finite(lat_v) & is.finite(lon_v) & abs(lat_v) <= 90.0 & abs(lon_v) <= 180.0 &
    !(abs(lat_v) < 1e-4 & abs(lon_v) < 1e-4) & !is_cent
  exs_v <- if ("exsiccatae_key" %in% names(df)) .nhb_nz(df$exsiccatae_key) else rep("", n)
  exs_conf <- .rec_bool(df, "exsiccatae_taxonomic_conflict", n)
  st_v <- .nhb_norm_st(if ("stateProvince" %in% names(df)) df$stateProvince else rep("", n))
  cty_v <- .nhb_norm_cty(if ("county" %in% names(df)) df$county else rep("", n))
  ck_v <- ifelse(nzchar(st_v) & nzchar(cty_v), paste0(st_v, "||", cty_v), "")

  morph_cols <- c("PC1", "PC2", "PC3", "PC4", "PC5", "blade_length_mm", "blade_width_mm",
                  "aspect_ratio", "solidity", "basal_cordate_index", "stolon_bridge_score", "plant_height_cm")
  eco_cols <- c("bio1_temp_mean", "bio12_precip_annual", "fine_soil_ph", "fine_soil_sand",
                "fine_bedrock_depth_cm", "elevation_m", "ssurgo_disk_hydric_prob", "ssurgo_disk_outcrop_prob")
  Z_m <- .nhb_extract_std_mat(df, par_idx, morph_cols)
  Z_all <- .nhb_extract_std_mat(df, par_idx, c(morph_cols, eco_cols))
  rival_mu_list <- list()
  if (!is.null(Z_m)) {
    seed_st_u <- unique(st_v[seed_idx][nzchar(st_v[seed_idx])])
    riv_sps <- setdiff(unique(sp_all[ref_idx]), c("", target_parent, "Packera sp. nov.", "Unknown", "Unassigned_Packera"))
    if (length(seed_st_u) > 0L) {
      sym_sps <- unique(sp_all[ref_idx[st_v[ref_idx] %in% seed_st_u]])
      if (length(intersect(riv_sps, sym_sps)) > 0L) riv_sps <- intersect(riv_sps, sym_sps)
    }
    for (rsp in riv_sps) {
      r_ix <- ref_idx[sp_all[ref_idx] == rsp & !cross_sp_veto[ref_idx]]
      if (length(r_ix) >= 4L) rival_mu_list[[rsp]] <- apply(Z_m[r_ix, , drop = FALSE], 2L, stats::median, na.rm = TRUE)
    }
  }
  .nhb_beats_rivals_and_sheet <- function(ri, mu_m_ref, min_sheet_llr = 0.0) {
    if (is.null(Z_m) || length(mu_m_ref) == 0L) return(TRUE)
    check_vec <- function(zv) {
      if (length(rival_mu_list) == 0L) return(TRUE)
      ok_s <- is.finite(zv) & is.finite(mu_m_ref)
      if (sum(ok_s) < 2L) return(TRUE)
      d_s <- mean((zv[ok_s] - mu_m_ref[ok_s])^2)
      for (rmu in rival_mu_list) {
        ok_r <- ok_s & is.finite(rmu)
        if (sum(ok_r) >= 2L && mean((zv[ok_r] - rmu[ok_r])^2) < d_s) return(FALSE)
      }
      TRUE
    }
    if (!check_vec(Z_m[ri, ])) return(FALSE)
    if (nzchar(cat_v[ri])) {
      sibs <- which(cat_v == cat_v[ri])
      if (length(sibs) >= 2L) {
        z_sh <- apply(Z_m[sibs, , drop = FALSE], 2L, stats::median, na.rm = TRUE)
        llr_sh <- .nhb_student_t_llr(z_sh, mu_m_ref)
        if (is.finite(llr_sh) && llr_sh <= min_sheet_llr) return(FALSE)
        if (!check_vec(z_sh)) return(FALSE)
      }
    }
    TRUE
  }

  # 1. Exact exsiccatae duplicates and verified historical-slip anchors of matched_cid
  sib_set <- integer(0)
  seed_exs <- unique(exs_v[seed_idx][.nhb_is_numbered_exs(exs_v[seed_idx]) & !exs_conf[seed_idx]])
  if (length(seed_exs) > 0L) {
    sib_set <- union(sib_set, par_idx[exs_v[par_idx] %in% seed_exs & !exs_conf[par_idx]])
  }
  if (nzchar(matched_cid) && is.data.frame(vhc_df) && nrow(vhc_df) > 0L && "concept_id" %in% names(vhc_df)) {
    sup_v <- if ("is_superseded_by_specialist" %in% names(vhc_df)) (.rec_bool(vhc_df, "is_superseded_by_specialist", nrow(vhc_df))) else rep(FALSE, nrow(vhc_df))
    role_v <- if ("assignment_role" %in% names(vhc_df)) .nhb_nz(vhc_df$assignment_role) else rep("Candidate_Concept", nrow(vhc_df))
    hc_cats <- unique(.nhb_nz(vhc_df$catalogNumber[!sup_v & .nhb_nz(vhc_df$concept_id) == matched_cid & role_v %in% c("", "Candidate_Concept")]))
    if (length(hc_cats) > 0L) sib_set <- union(sib_set, par_idx[cat_v[par_idx] %in% hc_cats])
  }

  # 2. Scale-free Gabriel Graph (1969) Seeded Region-Growing across georeferenced parent localities
  seed_geo <- unique(c(seed_idx[geo_ok[seed_idx]], sib_set[geo_ok[sib_set]]))
  mu_q_m0 <- if (!is.null(Z_m)) apply(Z_m[unique(c(seed_idx, sib_set)), , drop = FALSE], 2L, stats::median, na.rm = TRUE) else numeric(0)
  par_geo <- par_idx[geo_ok[par_idx]]
  # Drop parent rows closer to a sympatric rival congener BEFORE Gabriel triangulation so misIDs cannot sever edges
  if (length(par_geo) > 0L && length(rival_mu_list) > 0L && length(mu_q_m0) > 0L) {
    par_geo <- par_geo[vapply(par_geo, function(ri) .nhb_beats_rivals_and_sheet(ri, mu_q_m0, min_sheet_llr = -0.25), logical(1L))]
  }
  n_gab_edges <- 0L
  if (length(seed_geo) >= 1L && length(par_geo) >= 2L) {
    # Map rows onto unique locality nodes (4-decimal rounding ~ 11 m colony resolution)
    pool_rows <- unique(c(seed_geo, par_geo))
    loc_key <- paste0(round(lat_v[pool_rows], 4), "|", round(lon_v[pool_rows], 4))
    u_keys <- unique(loc_key)
    rep_rows <- pool_rows[match(u_keys, loc_key)]
    # Cap exterior localities to the 220 closest to seed localities for fast O(M^2) Gabriel topology
    seed_lkeys <- unique(paste0(round(lat_v[seed_geo], 4), "|", round(lon_v[seed_geo], 4)))
    if (length(rep_rows) > 220L) {
      s_rep <- rep_rows[u_keys %in% seed_lkeys]
      D_s <- .rec_hav_mat(lat_v[rep_rows], lon_v[rep_rows], lat_v[s_rep], lon_v[s_rep])
      d_min_s <- apply(D_s, 1L, min)
      keep_k <- unique(c(which(u_keys %in% seed_lkeys), order(d_min_s)[seq_len(min(220L, length(rep_rows)))]))
      u_keys <- u_keys[keep_k]; rep_rows <- rep_rows[keep_k]
    }
    m_loc <- length(rep_rows)
    if (m_loc >= 2L) {
      D_loc <- .rec_hav_mat(lat_v[rep_rows], lon_v[rep_rows], lat_v[rep_rows], lon_v[rep_rows])
      gab <- .nhb_compute_gabriel_adj(D_loc)
      mst_l <- .rec_prim_mst(D_loc)
      w_mst <- sort(mst_l$w[is.finite(mst_l$w)])
      mu_q_all <- if (!is.null(Z_all)) apply(Z_all[unique(c(seed_idx, sib_set)), , drop = FALSE], 2L, stats::median, na.rm = TRUE) else numeric(0)
      mu_q_m <- if (!is.null(Z_m)) apply(Z_m[unique(c(seed_idx, sib_set)), , drop = FALSE], 2L, stats::median, na.rm = TRUE) else numeric(0)

      # Precompute GIS cross-boundary kappa between localities
      l3_loc <- extract_epa_l3_province_r(df[rep_rows, , drop = FALSE], .rec_norm_reg(.rec_chr(df[rep_rows, , drop = FALSE], c("epa_l4_code", "epa_l4_name"), m_loc)))
      lith_loc <- .rec_norm_lith(df[rep_rows, , drop = FALSE], m_loc)
      gis_loc <- compute_gis_point_microhabitat_flags_r(df[rep_rows, , drop = FALSE], lith_loc)
      seed_nodes <- which(u_keys %in% seed_lkeys)
      seed_arch <- infer_gis_habitat_archetype_r(df[rep_rows, , drop = FALSE], seed_nodes, rep(TRUE, m_loc), gis_loc)

      # First absorb all parent rows sitting on the exact same locality node (0 m colony)
      same_node_rows <- par_geo[paste0(round(lat_v[par_geo], 4), "|", round(lon_v[par_geo], 4)) %in% seed_lkeys]
      if (length(same_node_rows) > 0L) {
        for (ri in same_node_rows) {
          llr_m <- if (!is.null(Z_m) && length(mu_q_m) > 0L) .nhb_student_t_llr(Z_m[ri, ], mu_q_m) else NA_real_
          if ((!is.finite(llr_m) || llr_m > -0.15) && .nhb_beats_rivals_and_sheet(ri, mu_q_m, min_sheet_llr = -0.15)) sib_set <- union(sib_set, ri)
        }
      }

      # Seeded BFS region-growing across Gabriel edges
      visited <- rep(FALSE, m_loc); visited[seed_nodes] <- TRUE
      queue <- seed_nodes; q_hd <- 1L
      while (q_hd <= length(queue)) {
        cur <- queue[q_hd]; q_hd <- q_hd + 1L
        nbs <- which(gab[cur, ] & !visited)
        for (nb in nbs) {
          d_edge <- D_loc[cur, nb]
          # Block traversal across Zahn depth-2 + Reverse-Jackknife MST disjunction breaks
          if (length(w_mst) >= 3L && is.finite(d_edge) && d_edge >= 15.0) {
            w_l <- .rec_zahn_local_w(cur, mst_l$u, mst_l$v, mst_l$w, max_depth = 2L)
            if (length(w_l) < 2L) w_l <- w_mst
            mu_l <- mean(w_l); sd_l <- stats::sd(w_l); if (!is.finite(sd_l)) sd_l <- 0.0
            if ((d_edge > (mu_l + 2.0 * sd_l)) && (d_edge > 2.0 * max(mu_l, 1e-3)) && .rec_rjk_exceeds(w_mst, d_edge)) next
          }
          # Enforce EPA L3 and GIS microhabitat regime compatibility
          if (nzchar(l3_loc[cur]) && nzchar(l3_loc[nb]) && l3_loc[cur] != l3_loc[nb]) next
          if (seed_arch == "Azonal_Outcrop_Archipelago" && !isTRUE(gis_loc$is_outcrop_pt[nb])) next
          if (seed_arch == "Riparian_Hydro_Corridor" && !isTRUE(gis_loc$is_rip_pt[nb]) && !isTRUE(gis_loc$is_fen_pt[nb]) && isTRUE(gis_loc$is_dry_ridge[nb])) next
          if (seed_arch == "Azonal_Wetland_Seep_Fen" && !isTRUE(gis_loc$is_fen_pt[nb]) && !isTRUE(gis_loc$is_rip_pt[nb]) && isTRUE(gis_loc$is_dry_ridge[nb])) next

          nb_rows <- par_geo[paste0(round(lat_v[par_geo], 4), "|", round(lon_v[par_geo], 4)) == u_keys[nb]]
          if (length(nb_rows) == 0L) next
          # Evaluate Student-t morpho-ecological LLR for every row at this Gabriel neighbor
          acc_nb <- integer(0)
          for (ri in nb_rows) {
            llr_a <- if (!is.null(Z_all) && length(mu_q_all) > 0L) .nhb_student_t_llr(Z_all[ri, ], mu_q_all) else NA_real_
            llr_m <- if (!is.null(Z_m) && length(mu_q_m) > 0L) .nhb_student_t_llr(Z_m[ri, ], mu_q_m) else NA_real_
            if (is.finite(llr_a) && llr_a > 0.0 && (!is.finite(llr_m) || llr_m > 0.0) && .nhb_beats_rivals_and_sheet(ri, mu_q_m, min_sheet_llr = 0.0)) acc_nb <- c(acc_nb, ri)
          }
          if (length(acc_nb) > 0L) {
            visited[nb] <- TRUE; queue <- c(queue, nb); n_gab_edges <- n_gab_edges + 1L
            sib_set <- union(sib_set, acc_nb)
          }
        }
      }
    }
  }

  # 3. Check if the grown deme forms a Zahn + Reverse-Jackknife allopatric pocket; if so, admit concordant ungeoreferenced pocket-county siblings
  grown_all <- unique(c(seed_idx, sib_set))
  grown_ctys <- unique(ck_v[grown_all][nzchar(ck_v[grown_all])])
  ext_par <- setdiff(par_idx, grown_all)
  ext_par_out_cty <- ext_par[!(ck_v[ext_par] %in% grown_ctys)]
  allo_res <- is_zahn_rjk_allopatric_group_r(lat_v, lon_v, geo_ok, grown_all, ext_par_out_cty)
  is_allo <- isTRUE(allo_res$is_allopatric)

  if (is_allo && length(grown_ctys) > 0L) {
    mu_m_g <- if (!is.null(Z_m)) apply(Z_m[grown_all, , drop = FALSE], 2L, stats::median, na.rm = TRUE) else numeric(0)
    ungeo_cty <- setdiff(par_idx[!geo_ok[par_idx] & (ck_v[par_idx] %in% grown_ctys)], grown_all)
    for (ri in ungeo_cty) {
      llr_m <- if (!is.null(Z_m) && length(mu_m_g) > 0L) .nhb_student_t_llr(Z_m[ri, ], mu_m_g) else NA_real_
      # Inside a Zahn/RJK allopatric pocket, admit concordant (or unmeasured) county siblings cleanly
      if ((!is.finite(llr_m) || llr_m > -0.15) && .nhb_beats_rivals_and_sheet(ri, mu_m_g, min_sheet_llr = -0.15)) sib_set <- union(sib_set, ri)
    }
  }

  sib_set <- sort(unique(setdiff(sib_set, seed_idx)))
  list(
    aug_idx = sort(unique(c(seed_idx, sib_set))),
    sibling_idx = sib_set,
    ref_idx_clean = setdiff(ref_idx, sib_set),
    is_allopatric_pocket = is_allo,
    n_gabriel_edges = as.integer(n_gab_edges)
  )
}

match_novel_entity_to_historical_synonym_r <- function(
  df, er, ref_idx, target_parent, recommended_rank_raw,
  hist_concepts_df = NULL, vhc_df = NULL, complex_peers_df = NULL
) {
  no_hit <- list(
    matched = FALSE, concept_id = "", basionym_name = "", canonical_concept = "",
    recommended_packera_comb = "", nomenclatural_action_needed = "",
    publication_year = NA_integer_, original_rank = "", match_tier = "",
    d_morph_to_hc = NA_real_, upgraded_rank = recommended_rank_raw
  )
  delim_ranks <- c("Recommended_New_Species", "Candidate_New_Species_Pending_DNA",
                   "Recommended_Infraspecific_Variety", "Candidate_New_Variety_Pending_DNA")
  if (!(recommended_rank_raw %in% delim_ranks)) return(no_hit)
  if (!is.data.frame(hist_concepts_df) || nrow(hist_concepts_df) == 0L || !nzchar(target_parent)) return(no_hit)

  want_sp <- recommended_rank_raw %in% c("Recommended_New_Species", "Candidate_New_Species_Pending_DNA")
  allowed_parents <- target_parent
  if (want_sp && is.data.frame(complex_peers_df) && nrow(complex_peers_df) > 0L && all(c("species_standardized", "complex_id") %in% names(complex_peers_df))) {
    c_id <- .nhb_nz(complex_peers_df$complex_id[.nhb_nz(complex_peers_df$species_standardized) == target_parent])
    if (length(c_id) > 0L && nzchar(c_id[1L])) {
      allowed_parents <- unique(c(allowed_parents, .nhb_nz(complex_peers_df$species_standardized[.nhb_nz(complex_peers_df$complex_id) == c_id[1L]])))
    }
  }
  eval_tier_v <- if ("concept_eval_tier" %in% names(hist_concepts_df)) .nhb_nz(hist_concepts_df$concept_eval_tier) else rep("Full_Resurrection_Test", nrow(hist_concepts_df))
  hc_sub <- hist_concepts_df[(.nhb_nz(hist_concepts_df$parent_species) %in% allowed_parents) & (eval_tier_v != "Sporadic_Forma_Polymorphism"), , drop = FALSE]
  if (nrow(hc_sub) == 0L) return(no_hit)

  n <- nrow(df)
  lat_v <- .rec_num(df, c("decimalLatitude", "latitude"), n)
  lon_v <- .rec_num(df, c("decimalLongitude", "longitude"), n)
  is_cent <- .rec_bool(df, "is_centroid_or_inst_coord", n)
  geo_ok <- is.finite(lat_v) & is.finite(lon_v) & abs(lat_v) <= 90.0 & abs(lon_v) <= 180.0 & !is_cent
  cat_v <- .nhb_nz(df$catalogNumber)
  st_v <- .nhb_norm_st(if ("stateProvince" %in% names(df)) df$stateProvince else rep("", n))
  cty_v <- .nhb_norm_cty(if ("county" %in% names(df)) df$county else rep("", n))
  reg_v <- .nhb_norm_reg(if ("regional_group" %in% names(df)) df$regional_group else rep("", n))

  ent_cats <- unique(cat_v[er][nzchar(cat_v[er])])
  ent_sts <- unique(st_v[er][nzchar(st_v[er])])
  ent_ctys <- unique(cty_v[er][nzchar(cty_v[er])])
  ent_regs <- unique(reg_v[er][nzchar(reg_v[er])])
  er_geo <- er[geo_ok[er]]

  morph_cols <- c("PC1", "PC2", "PC3", "PC4", "PC5", "blade_length_mm", "blade_width_mm",
                  "aspect_ratio", "solidity", "basal_cordate_index", "stolon_bridge_score", "plant_height_cm")
  sp_all <- .nhb_nz(df$species_standardized)
  par_ref <- ref_idx[sp_all[ref_idx] == target_parent]
  Z_m <- if (length(par_ref) >= 4L) .nhb_extract_std_mat(df, par_ref, morph_cols) else NULL

  candidates <- list()
  for (i in seq_len(nrow(hc_sub))) {
    row_h <- hc_sub[i, , drop = FALSE]
    cid <- .nhb_nz(row_h$concept_id[1L])
    if (!nzchar(cid)) next
    # Physical slip / type anchors of this historical concept
    phys_cats <- character(0)
    if (is.data.frame(vhc_df) && nrow(vhc_df) > 0L && "concept_id" %in% names(vhc_df)) {
      sup_v <- if ("is_superseded_by_specialist" %in% names(vhc_df)) .rec_bool(vhc_df, "is_superseded_by_specialist", nrow(vhc_df)) else rep(FALSE, nrow(vhc_df))
      role_v <- if ("assignment_role" %in% names(vhc_df)) .nhb_nz(vhc_df$assignment_role) else rep("Candidate_Concept", nrow(vhc_df))
      phys_cats <- unique(.nhb_nz(vhc_df$catalogNumber[!sup_v & .nhb_nz(vhc_df$concept_id) == cid & role_v %in% c("", "Candidate_Concept")]))
    }
    typ_cats <- .rec_parse_set(if ("type_catalog_numbers" %in% names(row_h)) row_h$type_catalog_numbers[1L] else "")
    phys_cats <- unique(c(phys_cats, typ_cats))
    phys_idx <- which(cat_v %in% phys_cats)
    n_phys <- length(phys_cats)
    direct_slip_ov <- length(intersect(ent_cats, phys_cats)) > 0L

    # Gate 1: Two-Tier Geographic Priority Gate (Decision 2)
    lc_la <- suppressWarnings(as.numeric(row_h$locus_classicus_lat[1L]))
    lc_lo <- suppressWarnings(as.numeric(row_h$locus_classicus_lon[1L]))
    lc_r <- suppressWarnings(as.numeric(row_h$locus_classicus_radius_km[1L])); if (!is.finite(lc_r) || lc_r <= 0.0) lc_r <- 40.0
    lc_st <- .nhb_norm_st(if ("locus_classicus_state" %in% names(row_h)) row_h$locus_classicus_state[1L] else "")
    lc_ctys <- .nhb_norm_cty(unlist(strsplit(.nhb_nz(row_h$locus_classicus_counties[1L]), ";", fixed = TRUE)))
    lc_ctys <- lc_ctys[nzchar(lc_ctys)]
    lc_regs <- .nhb_norm_reg(unlist(strsplit(.nhb_nz(row_h$protologue_ecoregions[1L]), ";", fixed = TRUE)))
    lc_regs <- lc_regs[nzchar(lc_regs)]

    in_lc_rad <- is.finite(lc_la) && is.finite(lc_lo) && length(er_geo) > 0L && any(.rec_hav_mat(lat_v[er_geo], lon_v[er_geo], lc_la, lc_lo) <= lc_r)
    st_match <- !nzchar(lc_st) || (lc_st %in% ent_sts)
    in_lc_cty <- length(lc_ctys) > 0L && st_match && any(ent_ctys %in% lc_ctys)
    in_st_eco <- nzchar(lc_st) && (lc_st %in% ent_sts) && (length(lc_regs) == 0L || any(ent_regs %in% lc_regs))

    tier1_geo <- direct_slip_ov || in_lc_rad || in_lc_cty
    tier2_geo <- (n_phys >= 1L) && in_st_eco
    if (!tier1_geo && !tier2_geo) next

    # Gate 2: Microhabitat and Substrate Compatibility
    if (!.nhb_substrate_compatible_r(df, er, if ("protologue_substrate" %in% names(row_h)) row_h$protologue_substrate[1L] else "")) next

    # Gate 3: Morphological Concordance against Physical Historical Anchors (when available)
    d_m_hc <- NA_real_
    if (length(phys_idx) >= 1L && !is.null(Z_m)) {
      mu_e <- apply(Z_m[er, , drop = FALSE], 2L, stats::median, na.rm = TRUE)
      mu_h <- apply(Z_m[phys_idx, , drop = FALSE], 2L, stats::median, na.rm = TRUE)
      ok_f <- is.finite(mu_e) & is.finite(mu_h)
      if (sum(ok_f) >= 2L) {
        d_m_hc <- sqrt(mean((mu_e[ok_f] - mu_h[ok_f])^2))
        d_m_ss <- sqrt(mean(mu_e[ok_f]^2))
        if (is.finite(d_m_hc) && d_m_hc > 1.35 && (!is.finite(d_m_ss) || d_m_hc > 0.90 * d_m_ss) && !direct_slip_ov) next
      }
    }

    # ICN Art. 11.2 Rank-First Priority Scoring (Decision 3)
    orig_rk <- tolower(.nhb_nz(row_h$original_rank[1L]))
    rk_tier <- if (want_sp) {
      if (orig_rk %in% c("species_basionym", "sp.", "species")) 0L else 1L
    } else {
      if (orig_rk %in% c("var.", "subsp.", "ssp.")) 0L else 1L
    }
    pub_yr <- suppressWarnings(as.integer(row_h$publication_year[1L])); if (!is.finite(pub_yr)) pub_yr <- 9999L
    bas_nm <- .nhb_nz(row_h$basionym_name[1L])
    rec_var <- .nhb_nz(row_h$recommended_packera_var_name[1L])
    canon_c <- .nhb_nz(row_h$canonical_concept[1L])
    nom_act <- .nhb_nz(row_h$nomenclatural_action_needed[1L])
    rec_comb <- if (want_sp) {
      if (nzchar(bas_nm)) bas_nm else canon_c
    } else {
      if (nzchar(rec_var)) rec_var else canon_c
    }
    if (want_sp && rk_tier == 1L && !nzchar(nom_act)) nom_act <- "Requires_Packera_Comb_et_Stat_Nov"
    if (!want_sp && rk_tier == 1L && !nzchar(nom_act)) nom_act <- "Requires_Packera_Comb_et_Stat_Nov"

    candidates[[length(candidates) + 1L]] <- list(
      concept_id = cid, basionym_name = bas_nm, canonical_concept = canon_c,
      recommended_packera_comb = rec_comb, nomenclatural_action_needed = nom_act,
      publication_year = pub_yr, original_rank = orig_rk, rk_tier = rk_tier,
      direct_slip_ov = direct_slip_ov, has_phys = (n_phys >= 1L),
      d_morph_to_hc = if (is.finite(d_m_hc)) round(d_m_hc, 3) else NA_real_,
      match_tier = if (direct_slip_ov) "Direct_Historical_Slip_Match" else if (n_phys >= 1L) "Physical_Anchor_Priority_Match" else "Locus_Classicus_Protologue_Match"
    )
  }
  if (length(candidates) == 0L) return(no_hit)

  ord <- order(
    vapply(candidates, function(x) x$rk_tier, integer(1L)),
    vapply(candidates, function(x) if (isTRUE(x$direct_slip_ov)) 0L else 1L, integer(1L)),
    vapply(candidates, function(x) x$publication_year, integer(1L)),
    vapply(candidates, function(x) if (is.finite(x$d_morph_to_hc)) x$d_morph_to_hc else 9.9, numeric(1L)),
    vapply(candidates, function(x) x$concept_id, character(1L))
  )
  best <- candidates[[ord[1L]]]
  up_rank <- if (want_sp) "Resurrect_Historical_Species" else "Resurrect_Historical_Variety"
  list(
    matched = TRUE,
    concept_id = best$concept_id,
    basionym_name = best$basionym_name,
    canonical_concept = best$canonical_concept,
    recommended_packera_comb = best$recommended_packera_comb,
    nomenclatural_action_needed = best$nomenclatural_action_needed,
    publication_year = if (best$publication_year < 9999L) best$publication_year else NA_integer_,
    original_rank = best$original_rank,
    match_tier = best$match_tier,
    d_morph_to_hc = best$d_morph_to_hc,
    upgraded_rank = up_rank
  )
}
