# ==============================================================================
# Module: plantmatics/genomics/coalescent/step06_evolutionary_modes.R
# Four Vascular-Plant Evolutionary Delimitation Engines + Diagnostic Advisor:
#   1. Bifurcating Sexual MSC (`bifurcating_sexual_msc`)
#   2. Allopolyploid Subgenome Reticulation (`allopolyploid_subgenome_reticulation`)
#   3. Apomictic & Agamospermous Microspecies (`apomictic_clonal_microspecies`)
#   4. Homoploid Syngameons (`homoploid_syngameon`)
# Pure POSIX ERE compliant; deterministic across 1 vs N workers.
# ==============================================================================
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)

VALID_STEP06_EVO_MODES <- c(
  "auto",
  "bifurcating_sexual_msc",
  "allopolyploid_subgenome_reticulation",
  "apomictic_clonal_microspecies",
  "homoploid_syngameon"
)

.s06_evo_haversine_km <- function(lat1, lon1, lat2, lon2) {
  rad <- pi / 180.0
  dl <- (lat2 - lat1) * rad
  do <- (lon2 - lon1) * rad
  a <- sin(dl / 2.0)^2 + cos(lat1 * rad) * cos(lat2 * rad) * sin(do / 2.0)^2
  2.0 * 6371.0088 * asin(pmin(1.0, sqrt(pmax(0.0, a))))
}

.s06_evo_extract_ploidy <- function(pass_df) {
  n <- nrow(pass_df)
  for (cn in c("inferred_ploidy", "ploidy_level", "cytotype_ploidy", "ploidy")) {
    if (cn %in% names(pass_df)) {
      raw_v <- tolower(trimws(as.character(pass_df[[cn]])))
      num_v <- suppressWarnings(as.numeric(gsub("[^0-9.]", "", raw_v)))
      if (any(is.finite(num_v) & num_v >= 1.5)) return(num_v)
    }
  }
  rep(2.0, n)
}

.s06_evo_allele_sim_matrix <- function(dos_mat) {
  n <- nrow(dos_mat)
  sim <- diag(1.0, n)
  rownames(sim) <- rownames(dos_mat); colnames(sim) <- rownames(dos_mat)
  if (n < 2L) return(sim)
  max_d <- max(suppressWarnings(as.numeric(dos_mat)), na.rm = TRUE)
  scale_d <- if (is.finite(max_d) && max_d > 1.05) max_d else 1.0
  D_norm <- dos_mat / scale_d
  for (i in seq_len(n - 1L)) {
    for (j in (i + 1L):n) {
      ok <- is.finite(D_norm[i, ]) & is.finite(D_norm[j, ])
      s_ij <- if (sum(ok) >= 2L) max(0.0, 1.0 - mean(abs(D_norm[i, ok] - D_norm[j, ok]))) else NA_real_
      sim[i, j] <- s_ij; sim[j, i] <- s_ij
    }
  }
  sim
}

.s06_evo_connected_components <- function(adj_mat) {
  n <- nrow(adj_mat)
  comp <- integer(n)
  cid <- 0L
  for (i in seq_len(n)) {
    if (comp[i] != 0L) next
    cid <- cid + 1L
    queue <- i
    comp[i] <- cid
    while (length(queue) > 0L) {
      cur <- queue[1L]; queue <- queue[-1L]
      nbrs <- which(adj_mat[cur, ] & comp == 0L)
      if (length(nbrs) > 0L) {
        comp[nbrs] <- cid
        queue <- c(queue, nbrs)
      }
    }
  }
  comp
}

.s06_evo_popgen_diagnostics <- function(pass_df, dos_mat) {
  n <- nrow(dos_mat); m <- ncol(dos_mat)
  ploidy <- .s06_evo_extract_ploidy(pass_df)
  max_d <- max(suppressWarnings(as.numeric(dos_mat)), na.rm = TRUE)
  scale_d <- if (is.finite(max_d) && max_d > 1.05) max_d else 1.0
  P <- dos_mat / scale_d
  # Heterozygous call when normalized alternate allele fraction sits strictly inside (0.15, 0.85)
  het_mat <- is.finite(P) & (P > 0.15) & (P < 0.85)
  obs_het_per_sample <- rowMeans(het_mat, na.rm = TRUE)
  mean_ho <- mean(obs_het_per_sample, na.rm = TRUE)
  p_bar <- colMeans(P, na.rm = TRUE)
  he_loci <- 2.0 * p_bar * (1.0 - p_bar)
  mean_he <- mean(he_loci, na.rm = TRUE)
  f_is <- if (is.finite(mean_he) && mean_he > 1e-4) 1.0 - (mean_ho / mean_he) else 0.0

  sim_m <- .s06_evo_allele_sim_matrix(dos_mat)
  adj <- is.finite(sim_m) & (sim_m >= 0.96)
  diag(adj) <- TRUE
  mlg <- .s06_evo_connected_components(adj)
  mlg_ratio <- length(unique(mlg)) / max(1.0, as.numeric(n))

  poly_idx <- which(is.finite(ploidy) & ploidy >= 3.5)
  homeolog_het_frac <- if (length(poly_idx) > 0L) {
    # Fraction of loci showing persistent fixed/subgenome heterozygosity across polyploids
    mean(colMeans(het_mat[poly_idx, , drop = FALSE], na.rm = TRUE) >= 0.70, na.rm = TRUE)
  } else 0.0

  list(
    ploidy = ploidy,
    has_odd_ploidy = any(is.finite(ploidy) & (round(ploidy) %% 2L == 1L) & round(ploidy) >= 3L),
    has_even_polyploidy = any(is.finite(ploidy) & (round(ploidy) %% 2L == 0L) & round(ploidy) >= 4L),
    mean_ho = round(mean_ho, 4),
    mean_he = round(mean_he, 4),
    f_is = round(f_is, 4),
    mlg = mlg,
    n_mlg = length(unique(mlg)),
    mlg_ratio = round(mlg_ratio, 4),
    homeolog_het_frac = round(homeolog_het_frac, 4),
    sim_matrix = sim_m
  )
}

recommend_evolutionary_mode_r <- function(pass_df, dos_mat, bauplan_id = "", fbranch_max = NA_real_) {
  diag_s <- .s06_evo_popgen_diagnostics(pass_df, dos_mat)
  bid <- tolower(trimws(as.character(bauplan_id)[1L]))
  fb <- suppressWarnings(as.numeric(fbranch_max)[1L])
  if (!is.finite(fb)) fb <- 0.0

  if ((isTRUE(diag_s$has_odd_ploidy) && diag_s$mlg_ratio <= 0.75) ||
      (diag_s$f_is <= -0.35 && diag_s$mean_ho >= 0.45 && diag_s$mlg_ratio <= 0.65)) {
    rec <- "apomictic_clonal_microspecies"
    why <- sprintf("Odd-ploid or fixed-heterozygosity clonal signature (Ho=%.2f, FIS=%.2f, MLG_ratio=%.2f)", diag_s$mean_ho, diag_s$f_is, diag_s$mlg_ratio)
  } else if (isTRUE(diag_s$has_even_polyploidy) && (diag_s$homeolog_het_frac >= 0.20 || bid == "lycophyte_monilophyte_frond")) {
    rec <- "allopolyploid_subgenome_reticulation"
    why <- sprintf("Polyploid series with fixed homeolog heterozygosity (homeolog_frac=%.2f)", diag_s$homeolog_het_frac)
  } else if (fb >= 0.08 || (bid == "woody_simple_branch" && fb >= 0.04)) {
    rec <- "homoploid_syngameon"
    why <- sprintf("Localized contact-zone introgression (max f-branch=%.3f) with woody/syngameon architecture", fb)
  } else {
    rec <- "bifurcating_sexual_msc"
    why <- "Diploid/sexual population structure compatible with multispecies coalescent"
  }
  list(recommended_mode = rec, rationale = why, diagnostics = diag_s)
}

run_allopolyploid_subgenome_mode_r <- function(pass_df, dos_mat, min_diagnostic_loci = 4L) {
  ploidy <- .s06_evo_extract_ploidy(pass_df)
  taxa <- as.character(pass_df$species_standardized)
  max_d <- max(suppressWarnings(as.numeric(dos_mat)), na.rm = TRUE)
  P <- dos_mat / (if (is.finite(max_d) && max_d > 1.05) max_d else 1.0)
  u_taxa <- sort(unique(taxa[!is.na(taxa) & nzchar(taxa)]))

  sp_ploidy <- vapply(u_taxa, function(tx) stats::median(ploidy[taxa == tx], na.rm = TRUE), numeric(1L))
  dip_taxa <- u_taxa[sp_ploidy < 3.0]
  poly_taxa <- u_taxa[sp_ploidy >= 3.5]

  rows <- list()
  for (tx in u_taxa) {
    idx <- which(taxa == tx)
    pl_med <- sp_ploidy[[tx]]
    if (tx %in% dip_taxa || length(dip_taxa) < 2L) {
      rows[[length(rows) + 1L]] <- data.frame(
        taxon = tx, median_ploidy = pl_med, n_samples = length(idx),
        progenitor_1 = NA_character_, progenitor_2 = NA_character_,
        n_diagnostic_homeolog_loci = 0L, homeolog_additivity_score = NA_real_,
        subgenome_het_rate = round(mean(P[idx, , drop = FALSE] > 0.15 & P[idx, , drop = FALSE] < 0.85, na.rm = TRUE), 4),
        evolutionary_verdict = if (pl_med < 3.0) "Diploid_Progenitor_Lineage" else "Polyploid_Unresolved_Progenitors",
        stringsAsFactors = FALSE
      )
      next
    }
    best_add <- -1.0; best_p1 <- NA_character_; best_p2 <- NA_character_; best_nl <- 0L
    p_poly <- colMeans(P[idx, , drop = FALSE], na.rm = TRUE)
    het_poly <- colMeans(P[idx, , drop = FALSE] > 0.15 & P[idx, , drop = FALSE] < 0.85, na.rm = TRUE)
    for (a in seq_len(length(dip_taxa) - 1L)) {
      for (b in (a + 1L):length(dip_taxa)) {
        p1_tx <- dip_taxa[a]; p2_tx <- dip_taxa[b]
        m1 <- colMeans(P[taxa == p1_tx, , drop = FALSE], na.rm = TRUE)
        m2 <- colMeans(P[taxa == p2_tx, , drop = FALSE], na.rm = TRUE)
        diag_loci <- which(is.finite(m1) & is.finite(m2) & abs(m1 - m2) >= 0.70)
        if (length(diag_loci) < as.integer(min_diagnostic_loci)) next
        # Expected allopolyploid fixed homeolog genotype at diagnostic loci has allele fraction ~0.50 and high Ho
        dev_mid <- abs(p_poly[diag_loci] - 0.5 * (m1[diag_loci] + m2[diag_loci]))
        add_score <- mean((dev_mid <= 0.20) & (het_poly[diag_loci] >= 0.65), na.rm = TRUE)
        if (is.finite(add_score) && add_score > best_add) {
          best_add <- add_score; best_p1 <- p1_tx; best_p2 <- p2_tx; best_nl <- length(diag_loci)
        }
      }
    }
    verdict <- if (best_nl >= as.integer(min_diagnostic_loci) && best_add >= 0.60) {
      "Allopolyploid_Derivative_Species"
    } else {
      "Autopolyploid_Cytotype_Race"
    }
    rows[[length(rows) + 1L]] <- data.frame(
      taxon = tx, median_ploidy = pl_med, n_samples = length(idx),
      progenitor_1 = best_p1, progenitor_2 = best_p2,
      n_diagnostic_homeolog_loci = as.integer(best_nl),
      homeolog_additivity_score = if (best_add >= 0.0) round(best_add, 4) else NA_real_,
      subgenome_het_rate = round(mean(het_poly, na.rm = TRUE), 4),
      evolutionary_verdict = verdict,
      stringsAsFactors = FALSE
    )
  }
  list(mode = "allopolyploid_subgenome_reticulation", verdicts_df = do.call(rbind, rows))
}

run_apomictic_clonal_mode_r <- function(pass_df, dos_mat, clone_sim_thresh = 0.96, min_spread_km = 25.0, min_localities = 2L) {
  diag_s <- .s06_evo_popgen_diagnostics(pass_df, dos_mat)
  sim_m <- diag_s$sim_matrix
  adj <- is.finite(sim_m) & (sim_m >= as.numeric(clone_sim_thresh))
  diag(adj) <- TRUE
  mlg <- .s06_evo_connected_components(adj)
  taxa <- as.character(pass_df$species_standardized)
  lat <- if ("decimalLatitude" %in% names(pass_df)) suppressWarnings(as.numeric(pass_df$decimalLatitude)) else rep(NA_real_, nrow(pass_df))
  lon <- if ("decimalLongitude" %in% names(pass_df)) suppressWarnings(as.numeric(pass_df$decimalLongitude)) else rep(NA_real_, nrow(pass_df))
  max_d <- max(suppressWarnings(as.numeric(dos_mat)), na.rm = TRUE)
  P <- dos_mat / (if (is.finite(max_d) && max_d > 1.05) max_d else 1.0)
  sample_ho <- rowMeans(is.finite(P) & (P > 0.15) & (P < 0.85), na.rm = TRUE)

  rows <- list()
  for (cid in sort(unique(mlg))) {
    idx <- which(mlg == cid)
    n_c <- length(idx)
    dom_tx <- names(sort(table(taxa[idx]), decreasing = TRUE))[1L]
    pl_med <- stats::median(diag_s$ploidy[idx], na.rm = TRUE)
    ho_med <- stats::median(sample_ho[idx], na.rm = TRUE)
    ok_g <- is.finite(lat[idx]) & is.finite(lon[idx])
    max_km <- 0.0; n_locs <- 1L
    if (sum(ok_g) >= 2L) {
      la <- lat[idx][ok_g]; lo <- lon[idx][ok_g]
      n_locs <- length(unique(paste(round(la, 2), round(lo, 2), sep = "_")))
      for (a in seq_len(length(la) - 1L)) {
        d_vec <- .s06_evo_haversine_km(la[a], lo[a], la[(a + 1L):length(la)], lo[(a + 1L):length(lo)])
        max_km <- max(max_km, max(d_vec, na.rm = TRUE))
      }
    }
    is_clonal <- (n_c >= 2L) && (ho_med >= 0.45 || (is.finite(pl_med) && round(pl_med) %% 2L == 1L && round(pl_med) >= 3L))
    verdict <- if (is_clonal && max_km >= as.numeric(min_spread_km) && n_locs >= as.integer(min_localities)) {
      "Stabilized_Apomictic_Microspecies"
    } else if (is_clonal) {
      "Local_Clonal_Sport"
    } else {
      "Facultative_Sexual_Core"
    }
    rows[[length(rows) + 1L]] <- data.frame(
      mlg_id = sprintf("MLG_%d", cid),
      dominant_taxon = dom_tx,
      n_samples = as.integer(n_c),
      median_ploidy = pl_med,
      median_ho = round(ho_med, 4),
      n_distinct_localities = as.integer(n_locs),
      geographic_spread_km = round(max_km, 2),
      evolutionary_verdict = verdict,
      stringsAsFactors = FALSE
    )
  }
  list(mode = "apomictic_clonal_microspecies", mlg_assignments = mlg, verdicts_df = do.call(rbind, rows))
}

run_homoploid_syngameon_mode_r <- function(
  pass_df,
  dos_mat,
  morph_dist_by_pair = NULL,
  niche_overlap_by_pair = NULL,
  fbranch_by_pair = NULL,
  contact_zone_km = 25.0
) {
  taxa <- as.character(pass_df$species_standardized)
  u_taxa <- sort(unique(taxa[!is.na(taxa) & nzchar(taxa)]))
  lat <- if ("decimalLatitude" %in% names(pass_df)) suppressWarnings(as.numeric(pass_df$decimalLatitude)) else rep(NA_real_, nrow(pass_df))
  lon <- if ("decimalLongitude" %in% names(pass_df)) suppressWarnings(as.numeric(pass_df$decimalLongitude)) else rep(NA_real_, nrow(pass_df))
  sim_m <- .s06_evo_allele_sim_matrix(dos_mat)
  dist_m <- 1.0 - sim_m

  rows <- list()
  if (length(u_taxa) >= 2L) {
    for (a in seq_len(length(u_taxa) - 1L)) {
      for (b in (a + 1L):length(u_taxa)) {
        t1 <- u_taxa[a]; t2 <- u_taxa[b]
        pk <- paste(t1, t2, sep = "__vs__")
        i1 <- which(taxa == t1); i2 <- which(taxa == t2)
        is_contact_1 <- rep(FALSE, length(i1)); is_contact_2 <- rep(FALSE, length(i2))
        for (k1 in seq_along(i1)) {
          if (is.finite(lat[i1[k1]]) && is.finite(lon[i1[k1]])) {
            ok2 <- is.finite(lat[i2]) & is.finite(lon[i2])
            if (any(ok2)) {
              d_min <- min(.s06_evo_haversine_km(lat[i1[k1]], lon[i1[k1]], lat[i2[ok2]], lon[i2[ok2]]))
              is_contact_1[k1] <- is.finite(d_min) && (d_min <= as.numeric(contact_zone_km))
            }
          }
        }
        for (k2 in seq_along(i2)) {
          if (is.finite(lat[i2[k2]]) && is.finite(lon[i2[k2]])) {
            ok1 <- is.finite(lat[i1]) & is.finite(lon[i1])
            if (any(ok1)) {
              d_min <- min(.s06_evo_haversine_km(lat[i2[k2]], lon[i2[k2]], lat[i1[ok1]], lon[i1[ok1]]))
              is_contact_2[k2] <- is.finite(d_min) && (d_min <= as.numeric(contact_zone_km))
            }
          }
        }
        core1 <- i1[!is_contact_1]; core2 <- i2[!is_contact_2]
        if (length(core1) == 0L) core1 <- i1
        if (length(core2) == 0L) core2 <- i2
        d_core_btwn <- mean(dist_m[core1, core2, drop = FALSE], na.rm = TRUE)
        d_within <- mean(c(
          if (length(core1) >= 2L) dist_m[core1, core1][upper.tri(dist_m[core1, core1])] else NA_real_,
          if (length(core2) >= 2L) dist_m[core2, core2][upper.tri(dist_m[core2, core2])] else NA_real_
        ), na.rm = TRUE)
        if (!is.finite(d_within)) d_within <- 0.05
        d_contact_btwn <- if (any(is_contact_1) && any(is_contact_2)) mean(dist_m[i1[is_contact_1], i2[is_contact_2], drop = FALSE], na.rm = TRUE) else d_core_btwn
        core_sep_ratio <- d_core_btwn / max(d_within, 1e-4)

        fb_val <- if (!is.null(fbranch_by_pair) && pk %in% names(fbranch_by_pair)) as.numeric(fbranch_by_pair[[pk]]) else max(0.0, d_core_btwn - d_contact_btwn)
        morph_d <- if (!is.null(morph_dist_by_pair) && pk %in% names(morph_dist_by_pair)) as.numeric(morph_dist_by_pair[[pk]]) else NA_real_
        niche_d <- if (!is.null(niche_overlap_by_pair) && pk %in% names(niche_overlap_by_pair)) as.numeric(niche_overlap_by_pair[[pk]]) else NA_real_
        morph_ok <- is.finite(morph_d) && morph_d >= 2.0
        niche_ok <- is.finite(niche_d) && niche_d <= 0.45
        adaptive_cohesive <- (morph_ok && niche_ok) || (core_sep_ratio >= 1.8 && (morph_ok || niche_ok || (!is.finite(morph_d) && !is.finite(niche_d))))
        verdict <- if (adaptive_cohesive) {
          "Syngameon_Cohesive_Species"
        } else if (fb_val >= 0.08 && (any(is_contact_1) || any(is_contact_2))) {
          "Porous_Contact_Hybrid_Swarm"
        } else {
          "Panmictic_Introgressed_Complex"
        }
        rows[[length(rows) + 1L]] <- data.frame(
          pair = pk, taxon_1 = t1, taxon_2 = t2,
          n_contact_samples = as.integer(sum(is_contact_1) + sum(is_contact_2)),
          core_genetic_dist = round(d_core_btwn, 4),
          contact_genetic_dist = round(d_contact_btwn, 4),
          core_vs_within_ratio = round(core_sep_ratio, 3),
          fbranch_introgression = round(fb_val, 4),
          morph_mahal_d = morph_d,
          niche_schoener_d = niche_d,
          evolutionary_verdict = verdict,
          stringsAsFactors = FALSE
        )
      }
    }
  }
  vdf <- if (length(rows) > 0L) do.call(rbind, rows) else data.frame(pair = character(0), evolutionary_verdict = character(0), stringsAsFactors = FALSE)
  list(mode = "homoploid_syngameon", verdicts_df = vdf)
}

dispatch_step06_evolutionary_mode_r <- function(
  pass_df,
  dos_mat,
  mode = "auto",
  bauplan_id = "",
  fbranch_max = NA_real_,
  morph_dist_by_pair = NULL,
  niche_overlap_by_pair = NULL,
  fbranch_by_pair = NULL,
  contact_zone_km = 25.0,
  out_dir = ""
) {
  req_mode <- tolower(trimws(as.character(mode)[1L]))
  if (!(req_mode %in% VALID_STEP06_EVO_MODES)) req_mode <- "auto"
  adv <- recommend_evolutionary_mode_r(pass_df, dos_mat, bauplan_id = bauplan_id, fbranch_max = fbranch_max)
  active_mode <- if (req_mode == "auto") adv$recommended_mode else req_mode

  res <- if (active_mode == "allopolyploid_subgenome_reticulation") {
    run_allopolyploid_subgenome_mode_r(pass_df, dos_mat)
  } else if (active_mode == "apomictic_clonal_microspecies") {
    run_apomictic_clonal_mode_r(pass_df, dos_mat)
  } else if (active_mode == "homoploid_syngameon") {
    run_homoploid_syngameon_mode_r(
      pass_df, dos_mat,
      morph_dist_by_pair = morph_dist_by_pair,
      niche_overlap_by_pair = niche_overlap_by_pair,
      fbranch_by_pair = fbranch_by_pair,
      contact_zone_km = contact_zone_km
    )
  } else {
    taxa <- sort(unique(as.character(pass_df$species_standardized)))
    list(
      mode = "bifurcating_sexual_msc",
      verdicts_df = data.frame(
        taxon = taxa,
        evolutionary_verdict = rep("Sexual_MSC_Evaluated", length(taxa)),
        stringsAsFactors = FALSE
      )
    )
  }
  res$requested_mode <- req_mode
  res$active_mode <- active_mode
  res$recommended_mode <- adv$recommended_mode
  res$recommendation_rationale <- adv$rationale
  res$diagnostics <- adv$diagnostics[setdiff(names(adv$diagnostics), c("sim_matrix", "mlg", "ploidy"))]

  if (is.character(out_dir) && nzchar(trimws(out_dir))) {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    csv_p <- file.path(out_dir, "evolutionary_mode_verdicts.csv")
    tmp_c <- sprintf("%s.%d.tmp", csv_p, Sys.getpid())
    utils::write.csv(res$verdicts_df, file = tmp_c, row.names = FALSE)
    file.rename(tmp_c, csv_p)
    if (requireNamespace("jsonlite", quietly = TRUE)) {
      js_p <- file.path(out_dir, "evolutionary_mode_summary.json")
      tmp_j <- sprintf("%s.%d.tmp", js_p, Sys.getpid())
      jsonlite::write_json(
        list(
          requested_mode = res$requested_mode,
          active_mode = res$active_mode,
          recommended_mode = res$recommended_mode,
          rationale = res$recommendation_rationale,
          diagnostics = res$diagnostics
        ),
        path = tmp_j, auto_unbox = TRUE, pretty = TRUE
      )
      file.rename(tmp_j, js_p)
    }
  }
  res
}
