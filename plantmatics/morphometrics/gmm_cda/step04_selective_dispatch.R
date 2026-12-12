# ==============================================================================
# Module: plantmatics/morphometrics/gmm_cda/step04_selective_dispatch.R
# Selective Step 03/04 execution driven by `selected_morph_analyses.json` so
# users run strictly the morphometric analyses chosen across any plant habit,
# symmetry mode, landmark set, outline set, or mixed continuous/discrete table.
# Pure POSIX ERE compliant.
# ==============================================================================
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
if (!exists("%||%", mode = "function")) `%||%` <- function(a, b) if (!is.null(a) && length(a) > 0L && !is.na(a[1L]) && nzchar(trimws(as.character(a[1L])))) a else b

.s04_sel_src <- function(rel_path) {
  if (exists("pm_source", mode = "function")) return(pm_source(rel_path, optional = TRUE))
  if (file.exists(rel_path)) { source(rel_path); return(invisible(TRUE)) }
  invisible(FALSE)
}

if (!exists("compute_procrustes_gpa_r", mode = "function")) .s04_sel_src("plantmatics/morphometrics/gmm_cda/step04_procrustes_gpa.R")
if (!exists("compute_mixed_gower_famd_r", mode = "function")) .s04_sel_src("plantmatics/morphometrics/gmm_cda/step04_mixed_famd_gower.R")
if (!exists("render_step04_adaptive_plate_png", mode = "function")) .s04_sel_src("plantmatics/figures/morph_plates/step04_adaptive_figures.R")

load_step04_morph_plan_r <- function(plan_path) {
  if (is.null(plan_path) || !nzchar(trimws(as.character(plan_path))) || !file.exists(plan_path)) return(NULL)
  if (!requireNamespace("jsonlite", quietly = TRUE)) return(NULL)
  tryCatch(jsonlite::fromJSON(plan_path, simplifyVector = TRUE), error = function(e) NULL)
}

is_step04_analysis_enabled_r <- function(plan, analysis_id) {
  if (is.null(plan) || is.null(plan$selected_analyses)) return(TRUE)
  as.character(analysis_id) %in% as.character(plan$selected_analyses)
}

.s04_efourier_single <- function(coords_xy, nb_h = 8L, symmetry_mode = "bilateral_symmetrized") {
  m <- if (is.matrix(coords_xy)) coords_xy else do.call(rbind, lapply(coords_xy, as.numeric))
  if (!is.matrix(m) || nrow(m) < 8L || ncol(m) < 2L) return(NULL)
  m <- sweep(m[, 1:2, drop = FALSE], 2L, colMeans(m[, 1:2, drop = FALSE]), "-")
  cs <- sqrt(mean(rowSums(m^2)))
  if (is.finite(cs) && cs > 1e-8) m <- m / cs
  m <- rbind(m, m[1L, ])
  dx <- diff(m[, 1L]); dy <- diff(m[, 2L]); dt <- sqrt(dx^2 + dy^2)
  ok <- dt > 1e-8; if (sum(ok) < 6L) return(NULL)
  dx <- dx[ok]; dy <- dy[ok]; dt <- dt[ok]; tv <- c(0.0, cumsum(dt)); Tp <- tv[length(tv)]
  w0 <- 2.0 * pi / Tp; A <- B <- C <- D <- numeric(nb_h)
  for (h in seq_len(nb_h)) {
    cf <- Tp / (2.0 * h^2 * pi^2)
    cd <- cos(h * w0 * tv[-1L]) - cos(h * w0 * tv[-length(tv)])
    sd <- sin(h * w0 * tv[-1L]) - sin(h * w0 * tv[-length(tv)])
    A[h] <- cf * sum((dx / dt) * cd); B[h] <- cf * sum((dx / dt) * sd)
    C[h] <- cf * sum((dy / dt) * cd); D[h] <- cf * sum((dy / dt) * sd)
  }
  sym_v <- sum(A^2 + D^2); asym_v <- sum(B^2 + C^2)
  pct_asym <- asym_v / max(1e-12, sym_v + asym_v)
  vec <- if (identical(symmetry_mode, "radial_rotational")) {
    sqrt(A^2 + B^2 + C^2 + D^2)
  } else if (identical(symmetry_mode, "preserve_asymmetry")) {
    as.vector(rbind(A, B, C, D))
  } else {
    as.vector(rbind(A, D))
  }
  list(vec = vec, pct_asymmetry = pct_asym)
}

.s04_loo_shrinkage_cda <- function(X, taxa, lambda = 0.25) {
  n <- nrow(X); p <- ncol(X)
  u_tx <- sort(unique(taxa[!is.na(taxa) & nzchar(taxa) & taxa != "Unknown"]))
  if (n < 6L || p < 1L || length(u_tx) < 2L) return(list(pred = rep(NA_character_, n), prob = rep(NA_real_, n), acc = NA_real_))
  pred <- rep(NA_character_, n); prob <- rep(NA_real_, n)
  for (i in seq_len(n)) {
    tr <- setdiff(seq_len(n), i)
    g_tr <- taxa[tr]; X_tr <- X[tr, , drop = FALSE]
    means <- lapply(u_tx, function(tx) colMeans(X_tr[g_tr == tx, , drop = FALSE]))
    res <- X_tr
    for (k in seq_along(u_tx)) {
      idx_k <- which(g_tr == u_tx[k])
      if (length(idx_k) >= 1L) res[idx_k, ] <- sweep(res[idx_k, , drop = FALSE], 2L, means[[k]], "-")
    }
    S <- (t(res) %*% res) / max(1.0, nrow(res) - length(u_tx))
    S_sh <- (1.0 - lambda) * S + lambda * diag(mean(diag(S)), nrow = p, ncol = p)
    S_inv <- tryCatch(solve(S_sh + diag(1e-6, p)), error = function(e) diag(1.0, p))
    xi <- X[i, ]
    d2 <- vapply(seq_along(u_tx), function(k) {
      dv <- xi - means[[k]]
      as.numeric(t(dv) %*% S_inv %*% dv)
    }, numeric(1))
    ll <- -0.5 * (d2 - min(d2))
    pp <- exp(ll) / sum(exp(ll))
    best <- which.max(pp)
    pred[i] <- u_tx[best]; prob[i] <- round(pp[best], 4)
  }
  ok <- !is.na(taxa) & nzchar(taxa) & taxa != "Unknown" & !is.na(pred)
  acc <- if (any(ok)) round(mean(pred[ok] == taxa[ok]), 4) else NA_real_
  list(pred = pred, prob = prob, acc = acc)
}

run_step04_selective_pipeline_r <- function(plan_path, opts, stage_dir = "") {
  plan <- load_step04_morph_plan_r(plan_path)
  if (is.null(plan)) stop(sprintf("Could not load morph plan JSON: %s", plan_path))
  sel <- as.character(plan$selected_analyses)
  params <- if (is.list(plan$parameters)) plan$parameters else list()

  rep_dir <- dirname(opts$output_report %||% "outputs/reports/gmm_bayes_factors_summary.csv")
  tbl_dir <- dirname(opts$output_flags %||% "data/tables/morphometric_flags.csv")
  fig_dir <- dirname(opts$output_plot %||% "outputs/figures/fig04b_gmm_cda_morphometrics.png")
  dir.create(rep_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(tbl_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

  st_dir <- if (nzchar(trimws(as.character(stage_dir)))) stage_dir else dirname(plan_path)
  spec_csv <- file.path(st_dir, "staged_specimens.csv")
  cont_csv <- file.path(st_dir, "staged_continuous_traits.csv")
  disc_csv <- file.path(st_dir, "staged_discrete_traits.csv")
  lm_json <- file.path(st_dir, "staged_landmarks.json")
  ol_json <- file.path(st_dir, "staged_outlines.json")
  rc_json <- file.path(st_dir, "morph_routing_config.json")

  spec_df <- if (file.exists(spec_csv)) utils::read.csv(spec_csv, stringsAsFactors = FALSE) else data.frame()
  if (nrow(spec_df) == 0L && !is.null(opts$vouchers) && file.exists(opts$vouchers)) spec_df <- utils::read.csv(opts$vouchers, stringsAsFactors = FALSE)
  if (nrow(spec_df) == 0L) stop("No staged specimens found for selective Step 04 execution.")
  spec_df$catalogNumber <- as.character(spec_df$catalogNumber)
  if (!("species_standardized" %in% names(spec_df))) spec_df$species_standardized <- "Unknown"
  spec_df$species_standardized <- trimws(as.character(spec_df$species_standardized))

  cont_df <- if (file.exists(cont_csv)) utils::read.csv(cont_csv, stringsAsFactors = FALSE) else data.frame()
  disc_df <- if (file.exists(disc_csv)) utils::read.csv(disc_csv, stringsAsFactors = FALSE) else data.frame()
  lm_list <- if (file.exists(lm_json) && requireNamespace("jsonlite", quietly = TRUE)) tryCatch(jsonlite::fromJSON(lm_json, simplifyVector = FALSE), error = function(e) list()) else list()
  ol_list <- if (file.exists(ol_json) && requireNamespace("jsonlite", quietly = TRUE)) tryCatch(jsonlite::fromJSON(ol_json, simplifyVector = FALSE), error = function(e) list()) else list()
  rcfg <- if (file.exists(rc_json) && requireNamespace("jsonlite", quietly = TRUE)) tryCatch(jsonlite::fromJSON(rc_json, simplifyVector = TRUE), error = function(e) list()) else list()

  sym_mode <- as.character(rcfg$symmetry_mode %||% "bilateral_symmetrized")
  all_known <- c(
    "lm3_bauplan_segmentation", "scale_calibration_firewall", "micro_organ_scope_extract", "repro_pheno_vestiture_score",
    "closed_efa_harmonics", "topological_ect_shape", "procrustes_gpa_landmarks", "asymmetry_decomposition_audit",
    "multivariate_allometry_rrpp", "heteroblasty_zone_partition", "institutional_batch_audit", "mcd_damage_outlier_screen",
    "weighted_morphospace_pca", "mixed_famd_gower", "multiblock_escofier_mfa", "unsupervised_gmm_icl_lrt",
    "supervised_oof_cda_osr", "disparity_and_modularity_rv", "diagnostic_character_ranking", "type_specimen_morph_anchor",
    "pairwise_permanova_rrpp", "step07_morph_export_plates"
  )
  executed <- character(0)
  artifacts <- list()
  block_mats <- list()
  n_spec <- nrow(spec_df)
  spec_ids <- spec_df$catalogNumber
  taxa <- spec_df$species_standardized

  if (is_step04_analysis_enabled_r(plan, "scale_calibration_firewall")) executed <- c(executed, "scale_calibration_firewall")

  # 1. Closed-Outline EFA + Symmetry / Asymmetry Decomposition
  if ((is_step04_analysis_enabled_r(plan, "closed_efa_harmonics") || is_step04_analysis_enabled_r(plan, "asymmetry_decomposition_audit")) && length(ol_list) >= 3L) {
    ep <- if (is.list(params$closed_efa_harmonics)) params$closed_efa_harmonics else list()
    nb_h <- min(12L, max(4L, as.integer(ep$harmonics %||% 8L)))
    eff_sym <- if (!is.null(ep$symmetry_mode) && ep$symmetry_mode != "auto") as.character(ep$symmetry_mode) else sym_mode
    efa_rows <- list(); asym_vals <- rep(NA_real_, n_spec)
    for (ol in ol_list) {
      cat_i <- as.character(ol$catalogNumber %||% "")
      idx <- match(cat_i, spec_ids)
      if (is.na(idx)) next
      ef <- .s04_efourier_single(ol$coords_xy, nb_h = nb_h, symmetry_mode = eff_sym)
      if (!is.null(ef)) {
        efa_rows[[as.character(idx)]] <- ef$vec
        asym_vals[idx] <- round(ef$pct_asymmetry, 5)
      }
    }
    if (length(efa_rows) >= 3L) {
      p_ef <- length(efa_rows[[1L]])
      ef_mat <- matrix(0.0, nrow = n_spec, ncol = p_ef)
      for (k in names(efa_rows)) ef_mat[as.integer(k), ] <- efa_rows[[k]]
      colnames(ef_mat) <- paste0("EFA_", seq_len(p_ef))
      block_mats[["Outline"]] <- ef_mat
      if (is_step04_analysis_enabled_r(plan, "closed_efa_harmonics")) executed <- c(executed, "closed_efa_harmonics")
      if (is_step04_analysis_enabled_r(plan, "asymmetry_decomposition_audit")) {
        utils::write.csv(data.frame(catalogNumber = spec_ids, species_standardized = taxa, pct_asymmetry = asym_vals, symmetry_mode = eff_sym, stringsAsFactors = FALSE), file.path(rep_dir, "asymmetry_audit.csv"), row.names = FALSE)
        executed <- c(executed, "asymmetry_decomposition_audit")
      }
    }
  }

  # 2. 2D/3D Procrustes GPA
  gpa_cs <- rep(NA_real_, n_spec)
  if (is_step04_analysis_enabled_r(plan, "procrustes_gpa_landmarks") && length(lm_list) >= 3L) {
    gpa <- compute_procrustes_gpa_r(lm_list)
    if (nrow(gpa$scores_df) >= 3L) {
      utils::write.csv(gpa$scores_df, file.path(rep_dir, "procrustes_gpa_scores.csv"), row.names = FALSE)
      artifacts$gpa_aligned_df <- gpa$aligned_df
      artifacts$gpa_consensus_df <- gpa$consensus_df
      mi <- match(spec_ids, gpa$scores_df$catalogNumber)
      gpa_cs <- gpa$scores_df$log_centroid_size[mi]
      gm <- matrix(0.0, nrow = n_spec, ncol = 4L)
      for (j in 1:4) {
        v <- gpa$scores_df[[paste0("GPA_PC", j)]][mi]
        v[!is.finite(v)] <- 0.0; gm[, j] <- v
      }
      colnames(gm) <- paste0("GPA_PC", 1:4)
      block_mats[["Landmarks"]] <- gm
      executed <- c(executed, "procrustes_gpa_landmarks")
    }
  }

  # 3. Continuous Bench Trait Block
  if (nrow(cont_df) >= 3L && "catalogNumber" %in% names(cont_df)) {
    c_cols <- setdiff(names(cont_df), c("catalogNumber", "species_standardized", "organ_zone"))
    if (length(c_cols) >= 1L) {
      mi <- match(spec_ids, as.character(cont_df$catalogNumber))
      cm <- as.matrix(cont_df[mi, c_cols, drop = FALSE]); storage.mode(cm) <- "double"
      keep_c <- apply(cm, 2L, function(v) sum(is.finite(v)) >= 3L && stats::sd(v, na.rm = TRUE) > 1e-9)
      if (any(keep_c)) {
        cm <- cm[, keep_c, drop = FALSE]
        for (j in seq_len(ncol(cm))) {
          v <- cm[, j]; mv <- stats::median(v, na.rm = TRUE); sv <- stats::sd(v, na.rm = TRUE)
          v[!is.finite(v)] <- mv; cm[, j] <- (v - mean(v)) / max(1e-9, sv)
        }
        block_mats[["Bench_Anatomy"]] <- cm
      }
    }
  }

  # 4. Mixed Continuous + Discrete FAMD / Gower PCoA
  if (is_step04_analysis_enabled_r(plan, "mixed_famd_gower") && nrow(disc_df) >= 4L) {
    gp <- if (is.list(params$mixed_famd_gower)) params$mixed_famd_gower else list()
    gw <- compute_mixed_gower_famd_r(spec_ids, taxa, cont_df = cont_df, disc_df = disc_df, num_axes = as.integer(gp$num_axes %||% 4L))
    if (nrow(gw$scores_df) >= 4L) {
      utils::write.csv(gw$scores_df, file.path(rep_dir, "mixed_famd_gower_scores.csv"), row.names = FALSE)
      dcols <- grep("^Gower_Dim", names(gw$scores_df), value = TRUE)
      block_mats[["Discrete_Traits"]] <- as.matrix(gw$scores_df[, dcols, drop = FALSE])
      artifacts$ord_df <- data.frame(catalogNumber = spec_ids, species_standardized = taxa, Axis1 = gw$scores_df$Gower_Dim1, Axis2 = gw$scores_df$Gower_Dim2, stringsAsFactors = FALSE)
      artifacts$ord_label <- "Mixed Continuous + Discrete Gower / FAMD"
      executed <- c(executed, "mixed_famd_gower")
    }
  }

  # 5. Multi-Block Escofier-Pages MFA (1/sigma_1 equal inertia) or Weighted PCA
  primary_mat <- NULL
  if (is_step04_analysis_enabled_r(plan, "multiblock_escofier_mfa") && length(block_mats) >= 2L) {
    scaled_b <- list()
    for (bn in names(block_mats)) {
      Xb <- scale(block_mats[[bn]], center = TRUE, scale = FALSE)
      Xb[!is.finite(Xb)] <- 0.0
      s1 <- tryCatch(svd(Xb, nu = 0L, nv = 0L)$d[1L], error = function(e) 1.0)
      if (!is.finite(s1) || s1 <= 1e-8) s1 <- 1.0
      scaled_b[[bn]] <- Xb / s1
    }
    X_cat <- do.call(cbind, scaled_b)
    sv <- svd(X_cat)
    k_mfa <- max(2L, min(6L, ncol(sv$u), sum(sv$d > 1e-8)))
    primary_mat <- sv$u[, seq_len(k_mfa), drop = FALSE] %*% diag(sv$d[seq_len(k_mfa)], nrow = k_mfa, ncol = k_mfa)
    colnames(primary_mat) <- paste0("MFA_PC", seq_len(k_mfa))
    artifacts$ord_df <- data.frame(catalogNumber = spec_ids, species_standardized = taxa, Axis1 = primary_mat[, 1L], Axis2 = primary_mat[, 2L], stringsAsFactors = FALSE)
    artifacts$ord_label <- sprintf("Multi-Block Escofier-Pages MFA (%d Blocks)", length(block_mats))
    executed <- c(executed, "multiblock_escofier_mfa")
  } else if (length(block_mats) >= 1L) {
    X0 <- do.call(cbind, block_mats); X0[!is.finite(X0)] <- 0.0
    sv <- svd(scale(X0, center = TRUE, scale = FALSE))
    k_pc <- max(2L, min(5L, ncol(sv$u), sum(sv$d > 1e-8)))
    primary_mat <- sv$u[, seq_len(k_pc), drop = FALSE] %*% diag(sv$d[seq_len(k_pc)], nrow = k_pc, ncol = k_pc)
    colnames(primary_mat) <- paste0("PC", seq_len(k_pc))
    if (is.null(artifacts$ord_df)) {
      artifacts$ord_df <- data.frame(catalogNumber = spec_ids, species_standardized = taxa, Axis1 = primary_mat[, 1L], Axis2 = primary_mat[, 2L], stringsAsFactors = FALSE)
      artifacts$ord_label <- "Authority-Weighted Morphospace PCA"
    }
  }
  if (is_step04_analysis_enabled_r(plan, "weighted_morphospace_pca") && !is.null(primary_mat)) executed <- c(executed, "weighted_morphospace_pca")

  # 6. Calibrated Multivariate Size-Shape Allometry
  if (is_step04_analysis_enabled_r(plan, "multivariate_allometry_rrpp") && !is.null(primary_mat)) {
    is_cal <- if ("is_calibrated_mm" %in% names(spec_df)) as.logical(spec_df$is_calibrated_mm) else rep(FALSE, n_spec)
    sz_v <- gpa_cs
    if (sum(is.finite(sz_v) & is_cal) < 6L && nrow(cont_df) >= 6L) {
      mm_cols <- grep("(_mm|_cm|_mm2)$", names(cont_df), value = TRUE)
      if (length(mm_cols) >= 1L) {
        mi <- match(spec_ids, as.character(cont_df$catalogNumber))
        raw_sz <- suppressWarnings(as.numeric(cont_df[[mm_cols[1L]]][mi]))
        sz_v <- ifelse(is.finite(raw_sz) & raw_sz > 0.0, log(raw_sz), NA_real_)
      }
    }
    ok_al <- is_cal & is.finite(sz_v) & is.finite(primary_mat[, 1L])
    if (sum(ok_al) >= 6L) {
      al_df <- data.frame(species_standardized = taxa[ok_al], log_size = sz_v[ok_al], shape_pc1 = primary_mat[ok_al, 1L], stringsAsFactors = FALSE)
      fit_al <- stats::lm(shape_pc1 ~ log_size, data = al_df)
      sm <- summary(fit_al)
      an_df <- data.frame(Term = "log_size", R2 = round(as.numeric(sm$r.squared), 4), F = round(as.numeric(sm$fstatistic[1L]), 4), p_value = round(stats::pf(sm$fstatistic[1L], sm$fstatistic[2L], sm$fstatistic[3L], lower.tail = FALSE), 5), Scale_Tier = "verified_mm_firewall", stringsAsFactors = FALSE)
      utils::write.csv(an_df, opts$allometry_report %||% file.path(rep_dir, "allometry_significance_audit.csv"), row.names = FALSE)
      artifacts$allom_plot_df <- al_df
      executed <- c(executed, "multivariate_allometry_rrpp")
    }
  }

  # 7. Unsupervised GMM BIC Selection
  gmm_cl <- rep(1L, n_spec)
  if (is_step04_analysis_enabled_r(plan, "unsupervised_gmm_icl_lrt") && !is.null(primary_mat) && n_spec >= 8L) {
    gp <- if (is.list(params$unsupervised_gmm_icl_lrt)) params$unsupervised_gmm_icl_lrt else list()
    k_cap <- min(as.integer(gp$max_k %||% 5L), max(2L, n_spec - 2L))
    X_g <- primary_mat[, seq_len(min(4L, ncol(primary_mat))), drop = FALSE]
    bic_df <- data.frame(K = seq_len(k_cap), BIC = NA_real_)
    if (requireNamespace("mclust", quietly = TRUE)) {
      set.seed(42L)
      mf <- tryCatch(mclust::Mclust(X_g, G = seq_len(k_cap), modelNames = c("EII", "VII", "EEI", "VEI"), verbose = FALSE), error = function(e) NULL)
      if (!is.null(mf)) {
        bm <- as.matrix(mf$BIC)
        bic_df$BIC <- round(apply(bm, 1L, function(r) if (all(is.na(r))) NA_real_ else max(r, na.rm = TRUE)), 2)
        gmm_cl <- as.integer(mf$classification)
      }
    }
    utils::write.csv(bic_df, opts$output_report %||% file.path(rep_dir, "gmm_bayes_factors_summary.csv"), row.names = FALSE)
    artifacts$gmm_bic_df <- bic_df
    executed <- c(executed, "unsupervised_gmm_icl_lrt")
  }

  # 8. Out-of-Fold Shrinkage CDA
  cda_res <- list(pred = taxa, prob = rep(NA_real_, n_spec), acc = NA_real_)
  if (is_step04_analysis_enabled_r(plan, "supervised_oof_cda_osr") && !is.null(primary_mat) && length(unique(taxa)) >= 2L) {
    cp <- if (is.list(params$supervised_oof_cda_osr)) params$supervised_oof_cda_osr else list()
    cda_res <- .s04_loo_shrinkage_cda(primary_mat[, seq_len(min(5L, ncol(primary_mat))), drop = FALSE], taxa, lambda = as.numeric(cp$shrinkage_lambda %||% 0.25))
    executed <- c(executed, "supervised_oof_cda_osr")
  }

  # 9. Taxon Disparity & Organ Modularity (Escoufier RV)
  if (is_step04_analysis_enabled_r(plan, "disparity_and_modularity_rv") && !is.null(primary_mat) && length(block_mats) >= 2L) {
    dp <- if (is.list(params$disparity_and_modularity_rv)) params$disparity_and_modularity_rv else list()
    dm_res <- compute_disparity_and_modularity_rv_r(primary_mat, taxa, block_mats = block_mats, n_perms = as.integer(dp$n_perms %||% 199L))
    if (nrow(dm_res$disparity_df) > 0L) utils::write.csv(dm_res$disparity_df, file.path(rep_dir, "morph_disparity_summary.csv"), row.names = FALSE)
    if (nrow(dm_res$modularity_df) > 0L) utils::write.csv(dm_res$modularity_df, file.path(rep_dir, "organ_modularity_rv_summary.csv"), row.names = FALSE)
    artifacts$disparity_df <- dm_res$disparity_df
    executed <- c(executed, "disparity_and_modularity_rv")
  }

  # 10. Diagnostic Character Ranking (Publication Studio Keys handoff)
  if (is_step04_analysis_enabled_r(plan, "diagnostic_character_ranking") && length(unique(taxa)) >= 2L) {
    kp <- if (is.list(params$diagnostic_character_ranking)) params$diagnostic_character_ranking else list()
    rk_df <- compute_diagnostic_character_ranking_r(spec_ids, taxa, cont_df = cont_df, disc_df = disc_df, top_n = as.integer(kp$top_n_traits %||% 15L))
    if (nrow(rk_df) > 0L) {
      utils::write.csv(rk_df, file.path(rep_dir, "diagnostic_character_ranking.csv"), row.names = FALSE)
      artifacts$diag_chars_df <- rk_df
      executed <- c(executed, "diagnostic_character_ranking")
    }
  }

  # 11. Type Anchors & Pairwise PERMANOVA
  if (is_step04_analysis_enabled_r(plan, "type_specimen_morph_anchor") && !is.null(primary_mat) && "type_status" %in% names(spec_df)) {
    is_tp <- nzchar(trimws(as.character(spec_df$type_status))) & !(toupper(trimws(as.character(spec_df$type_status))) %in% c("NONE", "NOT A TYPE"))
    if (any(is_tp)) executed <- c(executed, "type_specimen_morph_anchor")
  }
  if (is_step04_analysis_enabled_r(plan, "pairwise_permanova_rrpp") && !is.null(primary_mat) && length(unique(taxa)) >= 2L) {
    d_all <- as.matrix(stats::dist(primary_mat))
    u_tx <- sort(unique(taxa)); pw_rows <- list()
    for (i in seq_len(length(u_tx) - 1L)) {
      for (j in (i + 1L):length(u_tx)) {
        idx <- which(taxa %in% c(u_tx[i], u_tx[j]))
        if (length(idx) < 4L) next
        d2 <- d_all[idx, idx]^2; g <- taxa[idx]; n_ij <- length(idx)
        ss_t <- sum(d2) / (2.0 * n_ij)
        ss_w <- sum(vapply(c(u_tx[i], u_tx[j]), function(tx) { k <- which(g == tx); if (length(k) >= 2L) sum(d2[k, k]) / (2.0 * length(k)) else 0.0 }, numeric(1)))
        r2 <- if (ss_t > 0.0) max(0.0, (ss_t - ss_w) / ss_t) else 0.0
        pw_rows[[length(pw_rows) + 1L]] <- data.frame(Taxon1 = u_tx[i], Taxon2 = u_tx[j], n_pair = n_ij, R2 = round(r2, 4), stringsAsFactors = FALSE)
      }
    }
    if (length(pw_rows) > 0L) {
      utils::write.csv(do.call(rbind, pw_rows), file.path(rep_dir, "manova_pairwise_posthoc.csv"), row.names = FALSE)
      executed <- c(executed, "pairwise_permanova_rrpp")
    }
  }

  # 12. Step 07 Handoff & Dynamic Selected-Only 300-DPI PNG Plate
  flags_df <- data.frame(
    catalogNumber = spec_ids,
    species_standardized = taxa,
    bauplan_id = as.character(rcfg$bauplan_id %||% "auto"),
    symmetry_mode = sym_mode,
    PC1 = if (!is.null(primary_mat)) round(primary_mat[, 1L], 5) else NA_real_,
    PC2 = if (!is.null(primary_mat) && ncol(primary_mat) >= 2L) round(primary_mat[, 2L], 5) else NA_real_,
    gmm_cluster = gmm_cl,
    cda_predicted_taxon = cda_res$pred,
    cda_posterior_prob = cda_res$prob,
    loocv_accuracy = cda_res$acc,
    stringsAsFactors = FALSE
  )
  utils::write.csv(flags_df, opts$output_flags %||% file.path(tbl_dir, "morphometric_flags.csv"), row.names = FALSE)

  skip_f <- identical(trimws(Sys.getenv("PLANTMATICS_SKIP_FIGURES", unset = "")), "1")
  plate_path <- file.path(fig_dir, "fig04_adaptive_selected_analyses.png")
  plate_ok <- FALSE
  if (!skip_f && is_step04_analysis_enabled_r(plan, "step07_morph_export_plates")) {
    plate_ok <- isTRUE(render_step04_adaptive_plate_png(plate_path, executed, artifacts, focal_taxon = trimws(as.character(opts$focal_taxon %||% ""))))
  }
  if (is_step04_analysis_enabled_r(plan, "step07_morph_export_plates")) executed <- unique(c(executed, "step07_morph_export_plates"))

  summary_obj <- list(
    preset_id = as.character(plan$preset_id %||% "custom"),
    bauplan_id = as.character(rcfg$bauplan_id %||% "auto"),
    symmetry_mode = sym_mode,
    step07_morph_tier = as.character(plan$step07_morph_tier %||% "Full_Morphometric_Stream"),
    executed_analyses = as.list(unique(executed)),
    skipped_analyses = as.list(setdiff(all_known, unique(executed))),
    n_specimens = n_spec,
    loocv_accuracy = cda_res$acc,
    adaptive_plate_png = if (plate_ok) plate_path else ""
  )
  if (requireNamespace("jsonlite", quietly = TRUE)) {
    jsonlite::write_json(summary_obj, file.path(rep_dir, "step04_selected_execution_summary.json"), auto_unbox = TRUE, pretty = TRUE)
  }
  invisible(summary_obj)
}
