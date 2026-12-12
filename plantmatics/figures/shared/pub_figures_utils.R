if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# [WORKER1_MODULAR_FACADE]
# ==============================================================================
# Script: plantmatics/figures/shared/pub_figures_utils.R
# Shared 300-DPI PNG publication utilities & modular figure-suite facade.
# ==============================================================================

.load_env <- environment()
if (!exists(".resolve_self_dir", mode = "function") && file.exists("plantmatics/core/r_bridge/db_r_common_utils.R")) source("plantmatics/core/r_bridge/db_r_common_utils.R", local = .load_env)
.pub_self_dir <- if (exists(".resolve_self_dir", mode = "function")) .resolve_self_dir("plantmatics/figures/shared", "pub_taxon_label_utils.R") else "plantmatics/figures/shared"
if (!exists(".__PLANTMATICS_PUB_FIGURES_LOADED__", envir = .load_env, inherits = FALSE)) {
  .pm_r <- normalizePath(file.path(.pub_self_dir, "..", "..", "core", "r_bridge", "pm_source.R"), mustWork = FALSE)
  if (!exists("pm_source", mode = "function") && file.exists(.pm_r)) source(.pm_r, local = .load_env)
  .cmn_r <- normalizePath(file.path(.pub_self_dir, "..", "..", "core", "r_bridge", "db_r_common_utils.R"), mustWork = FALSE)
  if (!exists("plantmatics_source_once", mode = "function") && file.exists(.cmn_r)) source(.cmn_r, local = .load_env)
  plantmatics_source_once("plantmatics/figures/shared/pub_taxon_label_utils.R", "format_predictor_labels", self_dirs = .pub_self_dir, local_env = .load_env)
  plantmatics_source_once("plantmatics/morphometrics/dissected_and_eco/dissected_leaf_utils.R", "fast_euclidean_permanova_trace", self_dirs = .pub_self_dir, local_env = .load_env)
  plantmatics_source_once("plantmatics/core/r_bridge/db_utils.R", "plantmatics_par_lapply", self_dirs = .pub_self_dir, local_env = .load_env)
  assign(".__PLANTMATICS_PUB_FIGURES_LOADED__", TRUE, envir = .load_env)
}

compute_spatial_balance_weights <- function(df, bandwidth_km = 25.0, regional_bandwidth_km = 75.0, active_mask = NULL, recompute = FALSE) {
  if (is.null(df) || nrow(df) == 0L) return(numeric(0))
  n_rows <- nrow(df)
  if (!isTRUE(recompute) && is.null(active_mask) && ("spatial_balance_weight" %in% names(df))) {
    w_in <- suppressWarnings(as.numeric(df$spatial_balance_weight))
    pos_w <- w_in[is.finite(w_in) & w_in > 0]
    if (length(pos_w) > 0L && any(abs(pos_w - 1.0) > 1e-6)) {
      w_in[!is.finite(w_in) | w_in <= 0] <- 1.0
      return(pmin(3.0, pmax(0.20, w_in)))
    }
  }
  sp_col <- if ("species_standardized" %in% names(df)) "species_standardized" else if ("scientificName" %in% names(df)) "scientificName" else if ("species_raw" %in% names(df)) "species_raw" else NULL
  taxa <- if (!is.null(sp_col)) as.character(df[[sp_col]]) else rep("Unknown", n_rows)
  taxa[is.na(taxa) | !nzchar(trimws(taxa))] <- "Unknown"

  if (!("decimalLatitude" %in% names(df)) || !("decimalLongitude" %in% names(df))) return(rep(1.0, n_rows))
  lats <- suppressWarnings(as.numeric(df$decimalLatitude))
  lons <- suppressWarnings(as.numeric(df$decimalLongitude))
  ok_geo <- is.finite(lats) & is.finite(lons) & (abs(lats) <= 90.0) & (abs(lons) <= 180.0)
  if ("is_centroid_or_inst_coord" %in% names(df)) {
    ok_geo <- ok_geo & !coerce_bool_vec_r(df$is_centroid_or_inst_coord, n = n_rows)
  }
  if ("authority_weight" %in% names(df)) {
    aw_num <- suppressWarnings(as.numeric(df$authority_weight))
    if (any(is.finite(aw_num) & aw_num > 0.0)) ok_geo <- ok_geo & is.finite(aw_num) & (aw_num > 0.0)
  } else if (is.null(active_mask) && ("determiner_tier" %in% names(df))) {
    dt_chr <- trimws(as.character(df$determiner_tier))
    is_tp <- if ("is_type_specimen" %in% names(df)) coerce_bool_vec_r(df$is_type_specimen, n = n_rows) else rep(FALSE, n_rows)
    is_pr <- if ("is_promoted_bronze" %in% names(df)) coerce_bool_vec_r(df$is_promoted_bronze, n = n_rows) else rep(FALSE, n_rows)
    if (any((dt_chr != "Tier_3_Bronze") | is_tp | is_pr, na.rm = TRUE)) {
      ok_geo <- ok_geo & ((dt_chr != "Tier_3_Bronze") | is_tp | is_pr)
    }
  }

  eval_cohort_kernel <- function(cohort_idx) {
    w_c <- rep(1.0, length(cohort_idx))
    if (length(cohort_idx) == 0L) return(w_c)
    tx_c <- taxa[cohort_idx]; u_sp <- unique(tx_c)
    eval_sp_k <- function(sp) {
      pos_sp <- which(tx_c == sp); geo_pos <- pos_sp[ok_geo[cohort_idx[pos_sp]]]
      if (length(geo_pos) < 2L) return(NULL)
      geo_rows <- cohort_idx[geo_pos]
      rlat <- (lats[geo_rows] * (pi / 180.0)) + 0.0; rlon <- (lons[geo_rows] * (pi / 180.0)) + 0.0
      coord_key <- paste(rlat, rlon, sep = "_"); u_keys <- unique(coord_key)
      inv_idx <- match(coord_key, u_keys); first_idx <- match(u_keys, coord_key)
      counts_u <- as.numeric(tabulate(inv_idx, nbins = length(u_keys)))
      u_lat <- lats[geo_rows][first_idx]; u_lon <- lons[geo_rows][first_idx]; n_u <- length(u_keys)
      if (n_u <= 2000L && !(length(u_sp) == 1L && n_u >= 1200L)) {
        dist_km <- packera_haversine_km(u_lat, u_lon, pairwise = TRUE, earth_radius_km = 6371.0088)
        kern_u <- matrix(exp(-(dist_km^2) / (2.0 * (bandwidth_km^2))) + 0.35 * exp(-(dist_km^2) / (2.0 * (regional_bandwidth_km^2))), nrow = n_u, ncol = n_u)
        diag(kern_u) <- 1.35; d_u <- as.numeric(kern_u %*% counts_u)
      } else {
        n_wb <- if (length(u_sp) == 1L && n_u >= 1200L && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(64L, ceiling(n_u / 500L)) else 1L
        b_list <- if (n_wb > 1L) parallel::splitIndices(n_u, min(n_u, n_wb)) else split(seq_len(n_u), ceiling(seq_len(n_u) / 1000L))
        eval_hb <- function(bi) {
          dk_b <- packera_haversine_km(u_lat[bi], u_lon[bi], u_lat, u_lon, pairwise = TRUE, earth_radius_km = 6371.0088)
          kb <- exp(-(dk_b^2) / (2.0 * (bandwidth_km^2))) + 0.35 * exp(-(dk_b^2) / (2.0 * (regional_bandwidth_km^2)))
          kb[cbind(seq_along(bi), bi)] <- 1.35
          as.numeric(kb %*% counts_u)
        }
        hb_res <- if (n_wb > 1L && exists("plantmatics_par_lapply", mode = "function")) plantmatics_par_lapply(b_list, eval_hb, mc.cores = n_wb, mc.preschedule = FALSE) else lapply(b_list, eval_hb)
        d_u <- unlist(hb_res, use.names = FALSE)
      }
      d_local <- (d_u - 0.35)[inv_idx]
      w_sp <- pmin(3.0, pmax(0.20, 1.0 / sqrt(pmax(d_local, 1e-8))))
      for (iter in 1:3) { m_cur <- mean(w_sp, na.rm = TRUE); if (is.finite(m_cur) && m_cur > 0) w_sp <- pmin(3.0, pmax(0.20, w_sp / m_cur)) }
      list(pos = geo_pos, w = round(w_sp, 6))
    }
    n_wk <- if (length(cohort_idx) >= 200L && length(u_sp) >= 2L && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(64L, length(u_sp)) else 1L
    sp_res <- if (n_wk > 1L && exists("plantmatics_par_lapply", mode = "function")) plantmatics_par_lapply(u_sp, eval_sp_k, mc.cores = n_wk, mc.preschedule = FALSE) else lapply(u_sp, eval_sp_k)
    for (rk in sp_res) if (!is.null(rk)) w_c[rk$pos] <- rk$w
    w_c
  }

  w_out <- rep(1.0, n_rows)
  use_split <- !is.null(active_mask) && (length(active_mask) == n_rows) && any(as.logical(active_mask), na.rm = TRUE)
  if (!use_split && ("authority_weight" %in% names(df))) {
    aw_v <- suppressWarnings(as.numeric(df$authority_weight))
    if (any(is.finite(aw_v) & aw_v > 0.0) && any(!is.finite(aw_v) | aw_v <= 0.0)) {
      active_mask <- is.finite(aw_v) & (aw_v > 0.0)
      use_split <- TRUE
    }
  }
  if (use_split) {
    act_m <- !is.na(active_mask) & as.logical(active_mask)
    act_idx <- which(act_m)
    pas_idx <- which(!act_m)
    w_out[act_idx] <- eval_cohort_kernel(act_idx)
    if (length(pas_idx) > 0L) w_out[pas_idx] <- eval_cohort_kernel(pas_idx)
  } else {
    w_out <- eval_cohort_kernel(seq_len(n_rows))
  }
  w_out
}

resolve_active_figures_dir <- function(explicit_dir = NULL, reference_path = NULL) {
  if (!is.null(explicit_dir) && nzchar(as.character(explicit_dir))) {
    fdir <- as.character(explicit_dir)
    if (!dir.exists(fdir)) dir.create(fdir, recursive = TRUE, showWarnings = FALSE)
    return(fdir)
  }
  env_run <- trimws(Sys.getenv("PLANTMATICS_RUN_DIR", unset = ""))
  if (!nzchar(env_run)) env_run <- trimws(Sys.getenv("PLANTMATICS_RUN_DIR", unset = ""))
  if (nzchar(env_run)) {
    fdir <- file.path(env_run, "outputs", "figures")
    if (!dir.exists(fdir)) dir.create(fdir, recursive = TRUE, showWarnings = FALSE)
    return(fdir)
  }
  if (!is.null(reference_path) && nzchar(as.character(reference_path))) {
    ref_p <- as.character(reference_path)
    if (grepl("\\.(pdf|png)$", ref_p, ignore.case = TRUE)) {
      fdir <- dirname(ref_p)
    } else {
      # e.g., <run_dir>/data/tables/file.csv -> <run_dir>/outputs/figures
      parent1 <- dirname(ref_p)
      parent2 <- dirname(parent1)
      if (basename(parent1) == "tables" && basename(parent2) == "data") {
        fdir <- file.path(dirname(parent2), "outputs", "figures")
      } else {
        fdir <- file.path(parent1, "figures")
      }
    }
    if (!dir.exists(fdir)) dir.create(fdir, recursive = TRUE, showWarnings = FALSE)
    return(fdir)
  }
  fdir <- file.path("outputs", "figures")
  if (!dir.exists(fdir)) dir.create(fdir, recursive = TRUE, showWarnings = FALSE)
  return(fdir)
}

# ==============================================================================
# EFA Outline Reconstruction Helper (300-DPI PNG Suites)
# ==============================================================================
reconstruct_efa_outline <- function(harm_vec, nb_pts = 120L) {
  if (is.null(harm_vec) || length(harm_vec) == 0) {
    theta <- seq(0, 2 * pi, length.out = nb_pts)
    return(cbind(x = 0.42 * cos(theta), y = 1.0 * sin(theta)))
  }
  nms <- names(harm_vec)
  v_num <- suppressWarnings(as.numeric(harm_vec))
  v_num[!is.finite(v_num)] <- 0.0
  names(v_num) <- nms

  if (!is.null(nms) && any(grepl("^[ABCD]_?[0-9]+$", nms, ignore.case = TRUE))) {
    clean_nms <- toupper(gsub("_", "", nms))
    names(v_num) <- clean_nms
    h_idx <- suppressWarnings(as.integer(gsub("[^0-9]", "", clean_nms)))
    K <- max(c(1L, h_idx[is.finite(h_idx)]), na.rm = TRUE)
    A <- numeric(K); B <- numeric(K); C <- numeric(K); D <- numeric(K)
    for (k in seq_len(K)) {
      if (paste0("A", k) %in% clean_nms) A[k] <- v_num[paste0("A", k)][1]
      if (paste0("B", k) %in% clean_nms) B[k] <- v_num[paste0("B", k)][1]
      if (paste0("C", k) %in% clean_nms) C[k] <- v_num[paste0("C", k)][1]
      if (paste0("D", k) %in% clean_nms) D[k] <- v_num[paste0("D", k)][1]
    }
  } else {
    K <- max(1L, floor(length(v_num) / 4L))
    A <- v_num[seq(1, by = 4, length.out = K)]
    B <- v_num[seq(2, by = 4, length.out = K)]
    C <- v_num[seq(3, by = 4, length.out = K)]
    D <- v_num[seq(4, by = 4, length.out = K)]
  }

  if (sum(A^2 + B^2 + C^2 + D^2) < 1e-12) {
    A[1] <- 0.0; B[1] <- -0.42; C[1] <- 0.95; D[1] <- 0.0
  }
  t_seq <- seq(0, 2 * pi, length.out = nb_pts)
  x <- numeric(nb_pts)
  y <- numeric(nb_pts)
  for (n in seq_len(K)) {
    nt <- n * t_seq
    x <- x + A[n] * cos(nt) + B[n] * sin(nt)
    y <- y + C[n] * cos(nt) + D[n] * sin(nt)
  }
  # Orient homologously using t = 0 (lamina_base at bottom y < 0, apex up y > 0)
  x_centered <- x - mean(x, na.rm = TRUE)
  y_centered <- y - mean(y, na.rm = TRUE)
  sign_tip <- if (is.finite(x_centered[1L]) && x_centered[1L] <= 0.0) 1.0 else -1.0
  cbind(x = -sign_tip * y_centered, y = sign_tip * x_centered)
}

compute_ari_pure <- function(labels_true, labels_pred) {
  tab <- table(as.character(labels_true), as.character(labels_pred))
  n <- sum(tab)
  if (n <= 1) return(0.0)
  choose2 <- function(v) sum(as.numeric(v) * (as.numeric(v) - 1.0) / 2.0)
  sum_ij <- choose2(tab)
  sum_i  <- choose2(rowSums(tab))
  sum_j  <- choose2(colSums(tab))
  n_pairs <- n * (n - 1.0) / 2.0
  expected <- (sum_i * sum_j) / max(n_pairs, 1.0)
  max_idx  <- 0.5 * (sum_i + sum_j)
  denom    <- max_idx - expected
  if (abs(denom) < 1e-12) return(0.0)
  round((sum_ij - expected) / denom, 3)
}

.resolve_scripts_figures_dir <- function() {
  if (dir.exists("plantmatics/figures/shared")) return("plantmatics/figures/shared")
  cand <- tryCatch(normalizePath(file.path(.pub_self_dir, "..", "shared"), mustWork = FALSE), error = function(e) "")
  if (nzchar(cand) && dir.exists(cand)) return(cand)
  "plantmatics/figures/shared"
}

.fig_mod_dir <- .resolve_scripts_figures_dir()
if (!exists(".__PLANTMATICS_PUB_FIGS_FACADE_LOADED__", envir = .load_env, inherits = FALSE)) {
  plantmatics_source_once("plantmatics/figures/shared/theme_plantmatics_pub.R", "save_packera_png_300", self_dirs = .fig_mod_dir, local_env = .load_env)
  plantmatics_source_once("plantmatics/figures/morph_plates/step04_figures.R", "render_step04_gmm_cda_png", self_dirs = .fig_mod_dir, local_env = .load_env)
  plantmatics_source_once("plantmatics/morphometrics/dissected_and_eco/pub_ecoregion_manova_utils.R", "render_fig04c_supervised_ecoregion_cda", self_dirs = .pub_self_dir, local_env = .load_env)
  plantmatics_source_once("plantmatics/figures/shared/pub_synthesis_plates.R", "render_step07_synthesis_plate_png", self_dirs = .pub_self_dir, local_env = .load_env)
  assign(".__PLANTMATICS_PUB_FIGS_FACADE_LOADED__", TRUE, envir = .load_env)
}

generate_step03_pub_figures <- function(
  efa_df,
  specimen_df,
  harm_mat = NULL,
  pca_fit = NULL,
  figures_dir = NULL,
  output_csv_path = NULL,
  sym_pca_fit = NULL
) {
  if (is_packera_skip_figures()) return(invisible(""))
  plantmatics_source_once("plantmatics/figures/morph_plates/step03_figures.R", "render_step03_figures_suite", self_dirs = .fig_mod_dir, local_env = .GlobalEnv)
  fdir <- resolve_active_figures_dir(figures_dir, output_csv_path)
  render_step03_figures_suite(
    efa_df = efa_df,
    specimen_df = specimen_df,
    harm_mat = harm_mat,
    pca_fit = pca_fit,
    figures_dir = fdir,
    output_csv_path = output_csv_path,
    sym_pca_fit = sym_pca_fit
  )
}

render_allometry_diagnostic_png <- function(sub_df, r2_size, p_size, r2_int, output_png, p_int = 1.0,
                                            r2_within = NA_real_, p_within = NA_real_,
                                            scale_tier = "verified_ruler", corrected = FALSE) {
  if (is_packera_skip_figures()) return(invisible(""))
  out_png <- if (!is.null(output_png) && nzchar(output_png)) normalize_png_path(output_png) else "outputs/figures/fig04a_foliar_allometry_audit.png"
  render_step04_allometry_png(
    sub_df = sub_df,
    r2_size = r2_size,
    p_size = p_size,
    r2_int = r2_int,
    output_path = out_png,
    p_int = p_int,
    r2_within = r2_within,
    p_within = p_within,
    scale_tier = scale_tier,
    corrected = corrected
  )
}

generate_step04_pub_figures <- function(
  audit_df,
  cda_res,
  gmm_res,
  figures_dir = NULL,
  reference_path = NULL,
  eco_cda_res = NULL,
  manova_res = NULL,
  batch_csv = NULL,
  ecoregion_plot_path = NULL
) {
  if (is_packera_skip_figures()) return(invisible(TRUE))
  fdir <- resolve_active_figures_dir(figures_dir, reference_path)
  canon_04b <- file.path(fdir, "fig04b_gmm_cda_morphometrics.png")
  ref_png <- if (!is.null(reference_path) && length(reference_path) == 1L && !is.na(reference_path) && nzchar(reference_path)) normalize_png_path(reference_path) else ""
  fn_04b <- function() render_step04_gmm_cda_png(
    audit_df = audit_df, cda_res = cda_res, gmm_res = gmm_res,
    output_path = if (nzchar(ref_png)) ref_png else canon_04b,
    feature_cols = if (!is.null(cda_res)) cda_res$selected_features else NULL, manova_res = manova_res
  )
  fn_04d <- function() {
    if (exists("render_step04d_diagnostic_png", mode = "function")) {
      render_step04d_diagnostic_png(audit_df = audit_df, cda_res = cda_res, figures_dir = fdir)
    }
  }
  jobs_04 <- list(fn_04b, fn_04d)
  if (exists("render_fig04c_supervised_ecoregion_cda", mode = "function")) {
    fn_04c <- function() render_fig04c_supervised_ecoregion_cda(
      audit_df = audit_df, eco_cda_res = eco_cda_res, gmm_res = gmm_res,
      figures_dir = fdir, output_plot_path = reference_path,
      manova_res = manova_res, batch_csv = batch_csv,
      ecoregion_plot_path = ecoregion_plot_path
    )
    jobs_04[[length(jobs_04) + 1L]] <- fn_04c
  }
  allow_sink_par <- identical(trimws(Sys.getenv("PLANTMATICS_ALLOW_SINK_PARALLEL", unset = "")), "1")
  n_w_04 <- if ((sink.number() == 0L || allow_sink_par) && length(jobs_04) >= 2L && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(3L, length(jobs_04)) else 1L
  if (n_w_04 >= 2L && exists("plantmatics_par_lapply", mode = "function")) {
    plantmatics_par_lapply(jobs_04, function(fn) fn(), mc.cores = n_w_04, mc.preschedule = FALSE)
  } else {
    lapply(jobs_04, function(fn) fn())
  }
  invisible(TRUE)
}
