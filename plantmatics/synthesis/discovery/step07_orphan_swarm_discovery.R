#!/usr/bin/env Rscript
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/synthesis/discovery/step07_orphan_swarm_discovery.R
# Project: Plantmatics Integrative Morphometrics and Phylogenomics Pipeline (NCU)
# Description:
#   Phase C1 De Novo Orphaned-Anomaly and Contact-Zone Hybrid-Swarm Discovery.
#   Clusters non-taphonomic quarantined anomalies (Misidentification_Exclude_Ambiguous,
#   Unsequenced_Intergrade_Quarantine, Inbound_Reassignment_Rejected, conformal NONE,
#   open_set_novelty_p < 0.05, and sub-threshold nothotaxa) via O(N log N) FNN
#   25-km chord adjacency unioned with shared EPA Level IV azonal substrate.
#   Evaluates deme covariance dispersion (Sigma_deme / Sigma_parent) and sympatric
#   two-parent 50:50 chord projection in parallel via plantmatics_par_lapply() with
#   deterministic per-deme seeds for 1-vs-N bit-exact parity.
# Pure POSIX ERE compliant (zero Perl escapes).
# ==============================================================================

if (!exists("clean_nonempty_chr_r", mode = "function") && file.exists("plantmatics/core/r_bridge/db_r_common_utils.R")) source("plantmatics/core/r_bridge/db_r_common_utils.R")
if (!exists("plantmatics_par_lapply", mode = "function") && file.exists("plantmatics/core/r_bridge/db_r_env_parallel.R")) source("plantmatics/core/r_bridge/db_r_env_parallel.R")

.os_nz <- function(x) {
  if (exists("clean_nonempty_chr_r", mode = "function")) return(clean_nonempty_chr_r(x))
  out <- trimws(as.character(x)); out[is.na(out) | tolower(out) %in% c("na", "nan", "none", "null")] <- ""; out
}

.os_num <- function(df, cols, n) {
  for (cl in cols) {
    if (cl %in% names(df)) {
      v <- suppressWarnings(as.numeric(df[[cl]]))
      if (any(is.finite(v))) return(v)
    }
  }
  rep(NA_real_, n)
}

.os_latlon_xyz <- function(lat_deg, lon_deg) {
  rlat <- lat_deg * pi / 180.0; rlon <- lon_deg * pi / 180.0
  cbind(cos(rlat) * cos(rlon), cos(rlat) * sin(rlon), sin(rlat))
}

.os_union_find_components <- function(n, edges_i, edges_j) {
  parent <- seq_len(n)
  find_r <- function(x) {
    while (parent[x] != x) { parent[x] <<- parent[parent[x]]; x <- parent[x] }
    x
  }
  if (length(edges_i) > 0L) {
    for (k in seq_along(edges_i)) {
      ra <- find_r(edges_i[k]); rb <- find_r(edges_j[k])
      if (ra != rb) {
        if (ra < rb) parent[rb] <- ra else parent[ra] <- rb
      }
    }
  }
  vapply(seq_len(n), find_r, integer(1L))
}

.os_gathering_key <- function(df) {
  n <- nrow(df)
  exs <- if ("exsiccatae_key" %in% names(df)) tolower(.os_nz(df$exsiccatae_key)) else rep("", n)
  rec <- if ("recordedBy" %in% names(df)) tolower(gsub("[^a-z]+", "", .os_nz(df$recordedBy))) else rep("", n)
  rno <- if ("recordNumber" %in% names(df)) tolower(gsub("[^a-z0-9]+", "", .os_nz(df$recordNumber))) else rep("", n)
  yr <- if ("year" %in% names(df)) .os_nz(df$year) else rep("", n)
  cat_v <- if ("catalogNumber" %in% names(df)) .os_nz(df$catalogNumber) else as.character(seq_len(n))
  ifelse(nzchar(exs), paste0("EXS:", exs),
    ifelse(nzchar(rec) & nzchar(rno), paste0("CR:", rec, ":", rno),
      ifelse(nzchar(rec) & nzchar(yr), paste0("CY:", rec, ":", yr), paste0("CAT:", cat_v))))
}

.os_azonal_key <- function(df) {
  n <- nrow(df)
  l4 <- if ("ecoregion_l4" %in% names(df)) .os_nz(df$ecoregion_l4) else if ("epa_level4_code" %in% names(df)) .os_nz(df$epa_level4_code) else if ("regional_group" %in% names(df)) .os_nz(df$regional_group) else rep("", n)
  sg <- tolower(if ("sgmc_lithology_class" %in% names(df)) .os_nz(df$sgmc_lithology_class) else rep("", n))
  lith <- .os_num(df, c("lithic_outcrop_index", "fine_rock_outcrop_prob"), n)
  wet <- if ("is_nwi_wetland" %in% names(df)) tolower(.os_nz(df$is_nwi_wetland)) %in% c("1", "true", "t", "yes") else rep(FALSE, n)
  sub_cls <- ifelse(grepl("ultramafic|serpentin", sg), "Ultramafic",
    ifelse(grepl("carbonate|limestone|dolomit", sg), "Carbonate",
      ifelse(grepl("shale|granit|flatrock", sg), "Lithic_Outcrop",
        ifelse(wet, "Fen_Wetland", ifelse(is.finite(lith) & lith >= 0.45, "Azonal_Outcrop", "")))))
  ifelse(nzchar(l4) & nzchar(sub_cls), paste0(l4, "::", sub_cls), "")
}

discover_orphan_and_swarm_demes_r <- function(
  quar_df,
  ref_df,
  max_km = 25.0,
  min_sheets = 3L,
  min_gatherings = 2L,
  seed = 42L
) {
  empty_res <- list(demes_df = data.frame(), vouchers_df = data.frame())
  if (!is.data.frame(quar_df) || nrow(quar_df) < min_sheets) return(empty_res)
  quar_df <- as.data.frame(quar_df, stringsAsFactors = FALSE)
  ref_df <- if (is.data.frame(ref_df)) as.data.frame(ref_df, stringsAsFactors = FALSE) else data.frame()

  # Deduplicate to one row per physical sheet (prioritizing rows with finite morphology)
  if ("catalogNumber" %in% names(quar_df)) {
    quar_df$._cat_u <- toupper(.os_nz(quar_df$catalogNumber))
    has_pc <- if ("PC1" %in% names(quar_df)) is.finite(suppressWarnings(as.numeric(quar_df$PC1))) else rep(FALSE, nrow(quar_df))
    quar_df <- quar_df[order(!has_pc, quar_df$._cat_u), , drop = FALSE]
    quar_df <- quar_df[!duplicated(quar_df$._cat_u) & nzchar(quar_df$._cat_u), , drop = FALSE]
  }
  nq <- nrow(quar_df)
  if (nq < min_sheets) return(empty_res)

  lat_q <- .os_num(quar_df, c("decimalLatitude", "latitude"), nq)
  lon_q <- .os_num(quar_df, c("decimalLongitude", "longitude"), nq)
  geo_i <- which(is.finite(lat_q) & is.finite(lon_q))
  az_q <- .os_azonal_key(quar_df)

  # Build O(N log N) spatial (<= max_km) + shared EPA-L4 azonal-substrate adjacency graph
  ei <- integer(0); ej <- integer(0)
  if (length(geo_i) >= 2L) {
    chord_r <- 2.0 * sin(min(pi, (as.numeric(max_km) * 1000.0) / 6371008.8) * 0.5)
    xyz_q <- .os_latlon_xyz(lat_q[geo_i], lon_q[geo_i])
    k_nn <- min(25L, length(geo_i))
    if (requireNamespace("FNN", quietly = TRUE)) {
      nn <- FNN::get.knnx(xyz_q, xyz_q, k = k_nn)
      for (u in seq_along(geo_i)) {
        hits <- which(is.finite(nn$nn.dist[u, ]) & nn$nn.dist[u, ] <= chord_r)
        for (h in hits) {
          v <- nn$nn.index[u, h]
          if (v > u) { ei <- c(ei, geo_i[u]); ej <- c(ej, geo_i[v]) }
        }
      }
    } else {
      dmat <- as.matrix(stats::dist(xyz_q))
      pairs_m <- which(dmat <= chord_r & upper.tri(dmat), arr.ind = TRUE)
      if (nrow(pairs_m) > 0L) { ei <- c(ei, geo_i[pairs_m[, 1L]]); ej <- c(ej, geo_i[pairs_m[, 2L]]) }
    }
  }
  for (ak in unique(az_q[nzchar(az_q)])) {
    ii <- which(az_q == ak)
    if (length(ii) >= 2L) {
      for (k in seq_len(length(ii) - 1L)) { ei <- c(ei, ii[k]); ej <- c(ej, ii[k + 1L]) }
    }
  }
  comp_id <- .os_union_find_components(nq, ei, ej)
  gath_q <- .os_gathering_key(quar_df)

  # Filter components meeting n >= min_sheets and >= min_gatherings
  cand_comps <- integer(0)
  for (cid in sort(unique(comp_id))) {
    idx_c <- which(comp_id == cid)
    if (length(idx_c) >= min_sheets && length(unique(gath_q[idx_c])) >= min_gatherings) {
      cand_comps <- c(cand_comps, cid)
    }
  }
  if (length(cand_comps) == 0L) return(empty_res)

  # Precompute shared reference morphospace covariance & per-species baseline dispersion once
  cand_mcols <- c("PC1", "PC2", "PC3", "PC4", "ECT_PC1", "ECT_PC2", "ECT_PC3",
                  "solidity", "aspect_ratio", "dissection_index", "basal_cordate_index",
                  "vest_peak_wool_frac", "vest_white_wool_frac", "petiole_to_blade_ratio")
  mcols <- intersect(cand_mcols, intersect(names(quar_df), names(ref_df)))
  sp_means <- list(); sp_sigma <- list(); sp_coords <- list(); S_inv <- NULL; mu_glob <- NULL; sd_glob <- NULL
  if (length(mcols) >= 2L && nrow(ref_df) >= 8L && "species_standardized" %in% names(ref_df)) {
    X_r <- as.matrix(sapply(mcols, function(cl) suppressWarnings(as.numeric(ref_df[[cl]]))))
    if (is.null(dim(X_r))) X_r <- matrix(X_r, nrow = nrow(ref_df), dimnames = list(NULL, mcols))
    ok_mc <- apply(X_r, 2L, function(v) sum(is.finite(v)) >= 6L && isTRUE(stats::sd(v[is.finite(v)]) > 1e-6))
    if (sum(ok_mc) >= 2L) {
      mcols <- mcols[ok_mc]; X_r <- X_r[, ok_mc, drop = FALSE]
      mu_glob <- apply(X_r, 2L, stats::median, na.rm = TRUE)
      sd_glob <- apply(X_r, 2L, function(v) { s <- stats::sd(v[is.finite(v)]); if (is.finite(s) && s > 1e-6) s else 1.0 })
      Z_r <- sweep(sweep(X_r, 2L, mu_glob, "-"), 2L, sd_glob, "/")
      sp_r <- .os_nz(ref_df$species_standardized)
      lat_r <- .os_num(ref_df, c("decimalLatitude", "latitude"), nrow(ref_df))
      lon_r <- .os_num(ref_df, c("decimalLongitude", "longitude"), nrow(ref_df))
      res_l <- list()
      for (sn in sort(unique(sp_r[nzchar(sp_r) & tolower(sp_r) != "packera sp. nov."]))) {
        ii <- which(sp_r == sn); if (length(ii) < 4L) next
        zm <- apply(Z_r[ii, , drop = FALSE], 2L, function(v) { vf <- v[is.finite(v)]; if (length(vf) > 0L) mean(vf) else 0.0 })
        sp_means[[sn]] <- zm
        rm <- sweep(Z_r[ii, , drop = FALSE], 2L, zm, "-"); rm[!is.finite(rm)] <- 0.0
        res_l[[sn]] <- rm
        g_ii <- ii[is.finite(lat_r[ii]) & is.finite(lon_r[ii])]
        if (length(g_ii) >= 1L) sp_coords[[sn]] <- cbind(lat_r[g_ii], lon_r[g_ii])
      }
      R_all <- do.call(rbind, res_l)
      if (!is.null(R_all) && nrow(R_all) >= 6L) {
        p_m <- ncol(R_all)
        S_w <- 0.75 * stats::cov(R_all) + 0.25 * diag(pmax(diag(stats::cov(R_all)), 1e-3), p_m)
        S_inv <- tryCatch(solve(S_w), error = function(e) diag(1.0 / pmax(diag(S_w), 1e-3), p_m))
        for (sn in names(res_l)) {
          d_s <- sqrt(pmax(0.0, rowSums((res_l[[sn]] %*% S_inv) * res_l[[sn]])) / p_m)
          sp_sigma[[sn]] <- stats::median(d_s[is.finite(d_s)], na.rm = TRUE)
        }
      }
    }
  }
  glob_sigma <- if (length(sp_sigma) > 0L) stats::median(unlist(sp_sigma), na.rm = TRUE) else 1.0
  if (!is.finite(glob_sigma) || glob_sigma <= 1e-4) glob_sigma <- 1.0

  eval_one_comp <- function(ci_idx) {
    cid <- cand_comps[ci_idx]
    idx_c <- which(comp_id == cid)
    sub <- quar_df[idx_c, , drop = FALSE]
    n_sh <- nrow(sub)
    n_ga <- length(unique(gath_q[idx_c]))
    c_lat <- stats::median(lat_q[idx_c], na.rm = TRUE); c_lon <- stats::median(lon_q[idx_c], na.rm = TRUE)
    sp_orig <- .os_nz(sub$species_standardized)
    dom_orig <- if (any(nzchar(sp_orig))) names(sort(table(sp_orig[nzchar(sp_orig)]), decreasing = TRUE))[1L] else "Packera sp."
    st_v <- if ("stateProvince" %in% names(sub)) .os_nz(sub$stateProvince) else rep("", n_sh)
    ct_v <- if ("county" %in% names(sub)) .os_nz(sub$county) else rep("", n_sh)
    geo_lbl <- paste(sort(unique(paste(st_v[nzchar(st_v)], ct_v[nzchar(st_v)], sep = ": "))), collapse = "; ")
    az_sub <- az_q[idx_c][nzchar(az_q[idx_c])]
    dom_az <- if (length(az_sub) > 0L) names(sort(table(az_sub), decreasing = TRUE))[1L] else ""
    yrs <- suppressWarnings(as.integer(.os_num(sub, c("year"), n_sh))); yrs <- yrs[is.finite(yrs) & yrs >= 1800L]
    yr_span <- if (length(yrs) >= 2L) (max(yrs) - min(yrs)) else 0L

    sigma_deme <- NA_real_; disp_ratio <- NA_real_; on_chord <- FALSE; chord_pair <- ""; min_d_orth <- NA_real_; near_sp <- dom_orig
    if (!is.null(S_inv) && length(mcols) >= 2L) {
      Xq <- as.matrix(sapply(mcols, function(cl) suppressWarnings(as.numeric(sub[[cl]]))))
      if (is.null(dim(Xq))) Xq <- matrix(Xq, nrow = n_sh, dimnames = list(NULL, mcols))
      Zq <- sweep(sweep(Xq, 2L, mu_glob, "-"), 2L, sd_glob, "/")
      for (j in seq_len(ncol(Zq))) Zq[!is.finite(Zq[, j]), j] <- 0.0
      p_m <- ncol(Zq)
      cen_q <- colMeans(Zq)
      dq <- sqrt(pmax(0.0, rowSums((sweep(Zq, 2L, cen_q, "-") %*% S_inv) * sweep(Zq, 2L, cen_q, "-"))) / p_m)
      sigma_deme <- round(stats::median(dq, na.rm = TRUE), 4)
      d_sp <- vapply(names(sp_means), function(sn) {
        dv <- cen_q - sp_means[[sn]]; sqrt(max(0.0, as.numeric(t(dv) %*% S_inv %*% dv)) / p_m)
      }, numeric(1L))
      if (length(d_sp) > 0L) near_sp <- names(d_sp)[which.min(d_sp)]
      ref_sig <- if (near_sp %in% names(sp_sigma) && is.finite(sp_sigma[[near_sp]]) && sp_sigma[[near_sp]] > 1e-4) sp_sigma[[near_sp]] else glob_sigma
      disp_ratio <- round(sigma_deme / ref_sig, 4)

      # Check sympatric parental chord across congeners present within 100 km (or all congeners if ungeoreferenced)
      sym_cands <- names(sp_means)
      if (is.finite(c_lat) && is.finite(c_lon) && length(sp_coords) >= 2L) {
        c_xyz <- as.numeric(.os_latlon_xyz(c_lat, c_lon))
        ch100 <- 2.0 * sin(min(pi, 100000.0 / 6371008.8) * 0.5)
        in_sym <- vapply(names(sp_means), function(sn) {
          if (!(sn %in% names(sp_coords))) return(FALSE)
          sxyz <- .os_latlon_xyz(sp_coords[[sn]][, 1L], sp_coords[[sn]][, 2L])
          min(sqrt(rowSums(sweep(sxyz, 2L, c_xyz, "-")^2))) <= ch100
        }, logical(1L))
        if (sum(in_sym) >= 2L) sym_cands <- names(sp_means)[in_sym]
      }
      if (length(sym_cands) >= 2L) {
        for (a in seq_len(length(sym_cands) - 1L)) for (b in seq.int(a + 1L, length(sym_cands))) {
          m1 <- sp_means[[sym_cands[a]]]; m2 <- sp_means[[sym_cands[b]]]
          ab <- m2 - m1; den <- as.numeric(t(ab) %*% S_inv %*% ab)
          if (!is.finite(den) || den <= 0.5) next
          t_p <- as.numeric(t(cen_q - m1) %*% S_inv %*% ab) / den
          if (is.finite(t_p) && t_p >= 0.20 && t_p <= 0.80) {
            orth <- (cen_q - m1) - t_p * ab
            d_o <- sqrt(max(0.0, as.numeric(t(orth) %*% S_inv %*% orth)) / p_m)
            if (is.finite(d_o) && (!is.finite(min_d_orth) || d_o < min_d_orth)) {
              min_d_orth <- round(d_o, 4)
              if (d_o <= 1.25) { on_chord <- TRUE; chord_pair <- paste(sym_cands[a], sym_cands[b], sep = " x ") }
            }
          }
        }
      }
    }
    tight_endemic <- (!is.finite(disp_ratio) || disp_ratio <= 1.25) && !on_chord
    stab_hyb <- on_chord && (!is.finite(disp_ratio) || disp_ratio <= 1.35) && (yr_span >= 5L || n_ga >= 3L)
    cls_lbl <- if (tight_endemic) "De_Novo_Candidate_Endemic" else if (stab_hyb) "Stabilized_Hybridogeneous_Swarm" else "Unstabilized_Contact_Hybrid_Swarm"
    list(
      idx_c = idx_c,
      row = data.frame(
        deme_id = "", deme_classification = cls_lbl, promote_to_phase_c2 = identical(cls_lbl, "De_Novo_Candidate_Endemic"),
        n_sheets = as.integer(n_sh), n_gatherings = as.integer(n_ga), year_span = as.integer(yr_span),
        dominant_portal_taxon = dom_orig, nearest_morph_congener = near_sp, putative_parent_pair = chord_pair,
        sigma_deme = sigma_deme, dispersion_ratio = disp_ratio, min_chord_orth_d = min_d_orth,
        azonal_substrate_key = dom_az, states_counties = geo_lbl,
        centroid_lat = if (is.finite(c_lat)) round(c_lat, 5) else NA_real_,
        centroid_lon = if (is.finite(c_lon)) round(c_lon, 5) else NA_real_,
        catalog_numbers = paste(sort(unique(.os_nz(sub$catalogNumber))), collapse = ";"),
        stringsAsFactors = FALSE
      )
    )
  }

  n_cc <- length(cand_comps)
  can_par <- (n_cc > 1L) && exists("plantmatics_par_lapply", mode = "function") && exists("resolve_plantmatics_workers", mode = "function") && (resolve_plantmatics_workers(n_cc, n_cc) >= 2L)
  if (can_par) { gc(FALSE); res_l <- plantmatics_par_lapply(seq_len(n_cc), eval_one_comp, mc.cores = resolve_plantmatics_workers(n_cc, n_cc)) }
  else { res_l <- lapply(seq_len(n_cc), eval_one_comp) }

  demes_df <- do.call(rbind, lapply(res_l, `[[`, "row"))
  cls_ord <- match(demes_df$deme_classification, c("De_Novo_Candidate_Endemic", "Stabilized_Hybridogeneous_Swarm", "Unstabilized_Contact_Hybrid_Swarm"))
  ord_d <- order(cls_ord, -demes_df$n_sheets, ifelse(is.finite(demes_df$centroid_lat), demes_df$centroid_lat, 999.0), demes_df$catalog_numbers)
  demes_df <- demes_df[ord_d, , drop = FALSE]; rownames(demes_df) <- NULL
  res_l <- res_l[ord_d]
  demes_df$deme_id <- sprintf("ORPHAN_DEME_%02d", seq_len(nrow(demes_df)))

  v_chunks <- lapply(seq_len(nrow(demes_df)), function(k) {
    sub_v <- quar_df[res_l[[k]]$idx_c, setdiff(names(quar_df), "._cat_u"), drop = FALSE]
    sub_v$deme_id <- demes_df$deme_id[k]
    sub_v$deme_classification <- demes_df$deme_classification[k]
    sub_v$promote_to_phase_c2 <- demes_df$promote_to_phase_c2[k]
    sub_v$nearest_morph_congener <- demes_df$nearest_morph_congener[k]
    sub_v
  })
  vouchers_df <- do.call(rbind, v_chunks); rownames(vouchers_df) <- NULL
  list(demes_df = demes_df, vouchers_df = vouchers_df)
}

main_orphan_swarm_discovery <- function(args = commandArgs(trailingOnly = TRUE)) {
  get_arg <- function(flag, dflt = "") { ix <- which(args == flag); if (length(ix) >= 1L && ix[1L] < length(args)) args[ix[1L] + 1L] else dflt }
  q_csv <- get_arg("--quarantine-csv"); r_csv <- get_arg("--ref-csv"); out_dir <- get_arg("--out-dir")
  if (!nzchar(q_csv) || !nzchar(out_dir)) stop("Provide --quarantine-csv, --ref-csv, and --out-dir.")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  q_df <- if (file.exists(q_csv) && file.info(q_csv)$size > 5L) utils::read.csv(q_csv, stringsAsFactors = FALSE) else data.frame()
  r_df <- if (nzchar(r_csv) && file.exists(r_csv) && file.info(r_csv)$size > 5L) utils::read.csv(r_csv, stringsAsFactors = FALSE) else data.frame()
  res <- discover_orphan_and_swarm_demes_r(q_df, r_df)
  write_atom <- function(d, p) { tp <- sprintf("%s.%d.tmp", p, Sys.getpid()); utils::write.csv(d, tp, row.names = FALSE); file.rename(tp, p) }
  write_atom(res$demes_df, file.path(out_dir, "orphan_and_swarm_demes.csv"))
  write_atom(res$vouchers_df, file.path(out_dir, "orphan_and_swarm_vouchers.csv"))
  skip_f <- tolower(trimws(Sys.getenv("PLANTMATICS_SKIP_FIGURES", unset = ""))) %in% c("1", "true", "yes") ||
            tolower(trimws(Sys.getenv("PLANTMATICS_DEFER_FIGURES", unset = ""))) %in% c("1", "true", "yes")
  if (!skip_f && file.exists("plantmatics/figures/synth_plates/step07_orphan_swarm_figures.R")) {
    source("plantmatics/figures/synth_plates/step07_orphan_swarm_figures.R")
    tryCatch(render_orphan_and_swarm_discovery_png(r_df, res$demes_df, res$vouchers_df, file.path(out_dir, "Figure_Orphan_and_Swarm_Discovery.png")), error = function(e) warning("Orphan figure warning: ", e$message))
  }
  cat(sprintf("ORPHAN_SWARM_DONE n_demes=%d n_vouchers=%d\n", nrow(res$demes_df), nrow(res$vouchers_df)))
  invisible(res)
}

if (sys.nframe() == 0L) main_orphan_swarm_discovery()
