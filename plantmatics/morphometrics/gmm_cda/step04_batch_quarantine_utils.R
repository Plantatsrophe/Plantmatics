if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/morphometrics/gmm_cda/step04_batch_quarantine_utils.R
# Step 04 v2 Automated Batch Quarantine, Log-Size/Tier-2 Standardization,
# Regularized Iterative PCA Imputation, Escofier-Pages Multi-Block MFA, and
# Hybrid .venv Python HGB/FriedmanRDA & Multivariate Student-t ECM Bridge.
# Pure POSIX ERE compliant.
# ==============================================================================

STEP04_UNCONDITIONAL_QUARANTINE_COLS <- c(
  "radiate_head_fraction", "radiate_head_fraction_std", "AR_inv", "AR_inv_std",
  "involucre_width_mm", "involucre_width_mm_std"
)

STEP04_RETIRED_VESTITURE_REGEX <- "^(vest_(gabor|glcm|lbp3|lap|chroma)|phyllary_glcm_contrast|blade_cie_|basal_zone_cie_|abaxial_cie_|cauline_cie_|basal_to_cauline_wool_delta)"

STEP04_TIER2_LEAF_RAW <- c(
  "ECT_PC4", "ECT_PC5", "ECT_PC6", "ECT_PC7", "ECT_PC8",
  "abs_C1_med", "abs_B2_med", "bas_blade_wid_q75", "bas_blade_wid_iqr",
  "bas_bci_max", "rosette_ECT1_iqr", "sinus_indentation_ratio", "lateral_lobe_count", "tooth_freq_per_cm",
  "vest_wool_whiteness_idx", "vest_white_wool_frac", "vest_peak_wool_frac", "vest_peak_whiteness_idx"
)

STEP04_TIER2_ORGAN_RAW <- c(
  "involucre_height_mm", "root_spread_ar", "stolon_bridge_score", "root_crown_width_mm", "root_branching_density",
  "axil_wool_gabor_aniso", "axil_wool_glcm_contrast",
  "phyllary_tip_melanism_l", "phyllary_tip_melanism_a", "corymb_span_mm", "corymb_flatness_ratio", "corymb_peduncle_spacing_mm"
)

STEP04_LOG_SIZE_RAW <- c(
  "log_centsize_mm", "log_area_mm2", "log_blade_width_mm", "log_blade_length_mm",
  "log_total_basal_leaf_length_mm", "log_rosette_span_mm",
  "log_petiole_length_mm", "log_petiole_width_mm", "log_plant_height_cm"
)

is_step04_visual_batch_trait <- function(col_nm) {
  grepl("^(blade_cie_|basal_zone_cie_|abaxial_cie_|cauline_cie_|vest_|axil_wool_|phyllary_|ray_|basal_to_cauline_wool_delta)", as.character(col_nm))
}

.resolve_step04_python_bin <- function() {
  for (cand in c(".venv/bin/python", "venv/bin/python", Sys.which("python3"))) {
    if (!is.na(cand) && nzchar(cand) && file.exists(cand)) return(cand)
  }
  ""
}

load_step04_v2_config <- function(cfg_path = "config/config.yaml") {
  out <- list(ridge_intraspecific_max = 0.75, cda_prior_tempering_alpha = 0.50, enable_hgb_multiorgan_bridge = TRUE, batch_quarantine_phys_max_eta2 = 0.05, batch_quarantine_vis_post_eb_max_eta2 = 0.03, ect_export_pcs = 8L)
  e1 <- if (exists("env_plantmatics_get", mode = "function")) env_plantmatics_get("PLANTMATICS_CONFIG_PATH") else { v <- trimws(Sys.getenv("PLANTMATICS_CONFIG_PATH", unset = "")); if (nzchar(v)) v else trimws(Sys.getenv("PLANTMATICS_CONFIG_PATH", unset = "")) }
  eff <- if (nzchar(e1) && file.exists(e1)) e1 else cfg_path
  if (!nzchar(eff) || !file.exists(eff) || !requireNamespace("yaml", quietly = TRUE)) return(out)
  raw_y <- tryCatch(yaml::read_yaml(eff), error = function(e) NULL)
  mm <- if (is.list(raw_y) && is.list(raw_y$morphometrics)) raw_y$morphometrics else NULL
  if (is.null(mm)) return(out)
  for (nm in c("ridge_intraspecific_max", "cda_prior_tempering_alpha", "batch_quarantine_phys_max_eta2", "batch_quarantine_vis_post_eb_max_eta2")) {
    if (!is.null(mm[[nm]])) { v <- suppressWarnings(as.numeric(mm[[nm]][1L])); if (is.finite(v)) out[[nm]] <- v }
  }
  if (!is.null(mm$enable_hgb_multiorgan_bridge)) out$enable_hgb_multiorgan_bridge <- isTRUE(as.logical(mm$enable_hgb_multiorgan_bridge[1L]))
  if (!is.null(mm$ect_export_pcs)) { ep <- suppressWarnings(as.integer(mm$ect_export_pcs[1L])); if (is.finite(ep) && ep >= 3L) out$ect_export_pcs <- ep }
  out
}

add_step04_log_size_and_tier2_cols <- function(closed_df, ref_idx) {
  n <- nrow(closed_df)
  if (n == 0L) return(closed_df)
  cal_ok <- if (exists("is_step04_calibrated_mm", mode = "function")) is_step04_calibrated_mm(closed_df) else rep(TRUE, n)
  if (!("total_basal_leaf_length_mm" %in% names(closed_df)) && ("blade_length_mm" %in% names(closed_df))) {
    blv <- suppressWarnings(as.numeric(closed_df$blade_length_mm)); plv <- if ("petiole_length_mm" %in% names(closed_df)) suppressWarnings(as.numeric(closed_df$petiole_length_mm)) else rep(0.0, n)
    plv[!is.finite(plv) | plv < 0.0] <- 0.0; closed_df$total_basal_leaf_length_mm <- ifelse(cal_ok & is.finite(blv) & blv > 0.0, round(blv + plv, 4), NA_real_)
  }
  log_map <- list(
    log_area_mm2 = "area_mm2", log_blade_width_mm = "blade_width_mm",
    log_blade_length_mm = "blade_length_mm", log_total_basal_leaf_length_mm = "total_basal_leaf_length_mm",
    log_rosette_span_mm = "rosette_span_mm", log_petiole_length_mm = "petiole_length_mm",
    log_petiole_width_mm = "petiole_width_mm", log_plant_height_cm = "plant_height_cm"
  )
  for (l_nm in names(log_map)) {
    src_nm <- log_map[[l_nm]]
    if (src_nm %in% names(closed_df)) {
      vv <- suppressWarnings(as.numeric(closed_df[[src_nm]]))
      ok <- cal_ok & is.finite(vv) & (vv > 1e-4)
      lv <- rep(NA_real_, n); lv[ok] <- round(log10(vv[ok]), 5)
      closed_df[[l_nm]] <- lv
    }
  }
  if (!("log_centsize_mm" %in% names(closed_df)) && ("area_mm2" %in% names(closed_df))) {
    aa <- suppressWarnings(as.numeric(closed_df$area_mm2))
    ok <- cal_ok & is.finite(aa) & (aa > 1e-4)
    lc <- rep(NA_real_, n); lc[ok] <- round(0.5 * log10(aa[ok]), 6)
    closed_df$log_centsize_mm <- lc
  } else if ("log_centsize_mm" %in% names(closed_df)) {
    lc <- suppressWarnings(as.numeric(closed_df$log_centsize_mm)); lc[!cal_ok] <- NA_real_
    closed_df$log_centsize_mm <- lc
  }
  # Preserve raw pre-EB visual columns for strictly fold-internal EB inside HGB CV, then center for unsupervised tables
  vis_t2 <- intersect(c("phyllary_tip_melanism_l", "phyllary_tip_melanism_a", "vest_wool_whiteness_idx", "vest_white_wool_frac", "axil_wool_gabor_aniso", "axil_wool_glcm_contrast"), names(closed_df))
  raw_vis_map <- list()
  for (vc in vis_t2) {
    vv <- suppressWarnings(as.numeric(closed_df[[vc]])); vf <- which(is.finite(vv))
    if (length(vf) >= 5L) {
      vr <- intersect(vf, ref_idx); if (length(vr) < 3L) vr <- vf
      s_v <- stats::sd(vv[vr]); if (is.finite(s_v) && s_v > 1e-6) { ov <- rep(NA_real_, n); ov[vf] <- round((vv[vf] - mean(vv[vr])) / s_v, 5); raw_vis_map[[paste0(vc, "_std")]] <- ov }
    }
  }
  if (length(raw_vis_map) > 0L) attr(closed_df, "raw_pre_eb_visual_std") <- raw_vis_map
  if (length(vis_t2) > 0L && exists("apply_eb_institution_batch_centering", mode = "function")) {
    closed_df <- apply_eb_institution_batch_centering(closed_df, target_cols = vis_t2, min_inst_n = 10L)
  }
  std_targets <- unique(intersect(c(STEP04_LOG_SIZE_RAW, STEP04_TIER2_LEAF_RAW, STEP04_TIER2_ORGAN_RAW, "auriculate_clasping_score"), names(closed_df)))
  for (col_nm in std_targets) {
    vv <- suppressWarnings(as.numeric(closed_df[[col_nm]])); closed_df[[col_nm]] <- vv
    vf <- which(is.finite(vv)); if (length(vf) < 5L) next
    vr <- intersect(vf, ref_idx); if (length(vr) < 3L) vr <- vf
    m_v <- mean(vv[vr]); s_v <- stats::sd(vv[vr])
    if (is.finite(s_v) && s_v > 1e-6) {
      out_v <- rep(NA_real_, n); out_v[vf] <- round((vv[vf] - m_v) / s_v, 5)
      closed_df[[paste0(col_nm, "_std")]] <- out_v
    }
  }
  closed_df
}

evaluate_step04_batch_quarantine <- function(df, cand_cols, ref_mask = NULL, phys_max_eta2 = 0.05, vis_post_eb_max_eta2 = 0.03, min_inst_n = 15L) {
  cand_cols <- unique(intersect(as.character(cand_cols), names(df)))
  uncond <- unique(c(intersect(cand_cols, STEP04_UNCONDITIONAL_QUARANTINE_COLS), grep(STEP04_RETIRED_VESTITURE_REGEX, cand_cols, value = TRUE)))
  uncond_df <- if (length(uncond) > 0L) data.frame(feature = uncond, is_visual = is_step04_visual_batch_trait(uncond), partial_eta_sq = NA_real_, p_value_bh = NA_real_, threshold = NA_real_, quarantined = TRUE, stringsAsFactors = FALSE) else NULL
  rem <- setdiff(cand_cols, uncond)
  if (length(rem) == 0L || !("institutionCode" %in% names(df)) || nrow(df) < 30L) {
    return(list(kept_cols = rem, quarantined_cols = uncond, audit_df = uncond_df))
  }
  inst_v <- trimws(as.character(df$institutionCode))
  inst_v[is.na(df$institutionCode) | !nzchar(inst_v)] <- NA_character_
  ok_base <- !is.na(inst_v)
  if (!is.null(ref_mask) && length(ref_mask) == nrow(df) && sum(ok_base & ref_mask) >= 20L) ok_base <- ok_base & as.logical(ref_mask)
  inst_tab <- table(inst_v[ok_base])
  rep_inst <- names(inst_tab[inst_tab >= as.integer(min_inst_n)])
  if (length(rep_inst) < 2L) return(list(kept_cols = rem, quarantined_cols = uncond, audit_df = uncond_df))
  sub_all <- df[ok_base & (inst_v %in% rep_inst), , drop = FALSE]
  sub_all$.inst <- droplevels(factor(trimws(as.character(sub_all$institutionCode))))
  sp_v <- if ("species_standardized" %in% names(sub_all)) as.character(sub_all$species_standardized) else rep("Packera", nrow(sub_all))
  sub_all$.sp <- droplevels(factor(ifelse(is.na(sp_v) | !nzchar(sp_v), "Packera", sp_v)))
  rg_v <- if ("regional_group" %in% names(sub_all)) trimws(as.character(sub_all$regional_group)) else rep("", nrow(sub_all))
  rg_ok <- !is.na(rg_v) & nzchar(rg_v) & !(rg_v %in% c("Unassigned", "Unknown", "NA"))
  if (length(unique(rg_v[rg_ok])) < 2L && "stateProvince" %in% names(sub_all)) {
    rg_v <- trimws(as.character(sub_all$stateProvince))
    rg_ok <- !is.na(rg_v) & nzchar(rg_v) & !(rg_v %in% c("Unassigned", "Unknown", "NA"))
  }
  if (length(unique(rg_v[rg_ok])) < 2L && all(c("decimalLatitude", "decimalLongitude") %in% names(sub_all))) {
    la_q <- suppressWarnings(as.numeric(sub_all$decimalLatitude)); lo_q <- suppressWarnings(as.numeric(sub_all$decimalLongitude))
    rg_ok <- is.finite(la_q) & is.finite(lo_q)
    rg_v <- ifelse(rg_ok, sprintf("G_%d_%d", as.integer(floor(la_q / 2.0)), as.integer(floor(lo_q / 2.0))), "Unassigned")
  }
  sub_all$.rg <- factor(ifelse(rg_ok, rg_v, "Unassigned"))
  w_all <- (if ("authority_weight" %in% names(sub_all)) suppressWarnings(as.numeric(sub_all$authority_weight)) else rep(1.0, nrow(sub_all))) *
    (if ("spatial_balance_weight" %in% names(sub_all)) suppressWarnings(as.numeric(sub_all$spatial_balance_weight)) else rep(1.0, nrow(sub_all)))
  w_all[!is.finite(w_all) | w_all <= 0] <- 1.0

  is_vis <- is_step04_visual_batch_trait(rem)
  eval_bq_one <- function(i) {
    fc <- rem[i]; yv <- suppressWarnings(as.numeric(sub_all[[fc]])); ok_i <- is.finite(yv); eta_v <- 0.0; pv_v <- 1.0
    if (sum(ok_i) < 20L || stats::var(yv[ok_i]) <= 1e-10) return(c(eta_v, pv_v))
    di <- sub_all[ok_i, c(".inst", ".sp", ".rg"), drop = FALSE]; di$.y <- yv[ok_i]; di$.inst <- droplevels(di$.inst); di$.sp <- droplevels(di$.sp); wi <- w_all[ok_i]
    if (nlevels(di$.inst) < 2L) return(c(eta_v, pv_v))
    has_sp <- nlevels(di$.sp) >= 2L; has_rg <- length(unique(as.character(di$.rg)[as.character(di$.rg) != "Unassigned"])) >= 2L
    cands <- list()
    if (has_rg) { r1 <- if (has_sp) ".sp + .rg" else ".rg"; cands[[1L]] <- list(r = stats::as.formula(paste(".y ~", r1)), f = stats::as.formula(paste(".y ~", r1, "+ .inst"))) }
    if (has_sp) cands[[length(cands) + 1L]] <- list(r = stats::as.formula(".y ~ .sp"), f = stats::as.formula(".y ~ .sp + .inst"))
    cands[[length(cands) + 1L]] <- list(r = stats::as.formula(".y ~ 1"), f = stats::as.formula(".y ~ .inst"))
    sel <- NULL
    for (cp in cands) { rf <- qr(stats::model.matrix(cp$f, data = di))$rank; rr <- qr(stats::model.matrix(cp$r, data = di))$rank; if (rf > rr && (nrow(di) - rf) >= 3L) { sel <- cp; break } }
    if (is.null(sel)) return(c(eta_v, pv_v))
    aov_c <- tryCatch(stats::anova(stats::lm(sel$r, data = di, weights = wi), stats::lm(sel$f, data = di, weights = wi)), error = function(e) NULL)
    if (is.null(aov_c) || nrow(aov_c) < 2L) return(c(eta_v, pv_v))
    ss_i <- max(0.0, as.numeric(aov_c[["Sum of Sq"]][2L])); ss_r <- max(0.0, as.numeric(aov_c$RSS[2L])); pv_i <- suppressWarnings(as.numeric(aov_c[["Pr(>F)"]][2L]))
    if (is.finite(ss_i) && is.finite(ss_r) && (ss_i + ss_r) > 1e-12) eta_v <- ss_i / (ss_i + ss_r)
    if (is.finite(pv_i)) pv_v <- pv_i
    if (isTRUE(is_vis[i])) {
      di_s <- di; di_s$.y <- abs(di$.y - stats::ave(di$.y, di$.sp, FUN = stats::median))
      aov_s <- tryCatch(stats::anova(stats::lm(sel$r, data = di_s, weights = wi), stats::lm(sel$f, data = di_s, weights = wi)), error = function(e) NULL)
      if (!is.null(aov_s) && nrow(aov_s) >= 2L) {
        ss_is <- max(0.0, as.numeric(aov_s[["Sum of Sq"]][2L])); ss_rs <- max(0.0, as.numeric(aov_s$RSS[2L])); pv_is <- suppressWarnings(as.numeric(aov_s[["Pr(>F)"]][2L]))
        if (is.finite(ss_is) && is.finite(ss_rs) && (ss_is + ss_rs) > 1e-12) {
          eta_s <- ss_is / (ss_is + ss_rs)
          if (eta_s >= 0.10 && is.finite(pv_is) && pv_is < 0.05) { eta_v <- max(eta_v, eta_s); pv_v <- min(pv_v, pv_is) }
        }
      }
    }
    c(eta_v, pv_v)
  }
  n_wbq <- if (length(rem) >= 6L && nrow(sub_all) >= 200L && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(64L, length(rem)) else 1L
  bq_res <- if (n_wbq > 1L && exists("plantmatics_par_lapply", mode = "function")) plantmatics_par_lapply(seq_along(rem), eval_bq_one, mc.cores = n_wbq, mc.preschedule = FALSE) else lapply(seq_along(rem), eval_bq_one)
  etas <- vapply(bq_res, `[`, numeric(1L), 1L); pvals <- vapply(bq_res, `[`, numeric(1L), 2L)
  q_bh <- stats::p.adjust(pvals, method = "BH")
  thr <- ifelse(is_vis, as.numeric(vis_post_eb_max_eta2), as.numeric(phys_max_eta2))
  drop_m <- (etas >= thr) & (q_bh < 0.05) & !grepl("^PC[0-9]+$", rem)
  quar_all <- unique(c(uncond, rem[drop_m]))
  kept_all <- rem[!drop_m]
  if (any(drop_m)) message(sprintf("[Batch Quarantine Gate] Quarantined %d batch-confounded traits: %s", sum(drop_m), paste(rem[drop_m], collapse = ", ")))
  aud <- data.frame(feature = rem, is_visual = is_vis, partial_eta_sq = round(etas, 5), p_value_bh = signif(q_bh, 4), threshold = thr, quarantined = drop_m, stringsAsFactors = FALSE)
  if (!is.null(uncond_df)) aud <- rbind(aud, uncond_df)
  list(kept_cols = kept_all, quarantined_cols = quar_all, audit_df = aud)
}

build_step04_mfa_blocks <- function(closed_df, pc_cols, kept_std_cols, ref_idx, min_cov = 0.70, min_ontogeny_cov = 0.90) {
  has_c <- function(cl, mc = min_cov) (cl %in% names(closed_df)) && (mean(is.finite(suppressWarnings(as.numeric(closed_df[[cl]][ref_idx])))) >= mc) && isTRUE(stats::sd(suppressWarnings(as.numeric(closed_df[[cl]][ref_idx])), na.rm = TRUE) > 1e-6)
  pool <- kept_std_cols[vapply(kept_std_cols, has_c, logical(1L))]
  ont_pool <- pool[vapply(pool, function(cl) has_c(cl, min_ontogeny_cov), logical(1L))]
  sz_raw_use <- if ("log_centsize_mm_std" %in% pool) setdiff(STEP04_LOG_SIZE_RAW, "log_area_mm2") else STEP04_LOG_SIZE_RAW
  blocks <- list(
    Outline = intersect(pc_cols, names(closed_df)),
    ECT = intersect(c(paste0("ECT_PC", seq_len(8L), "_std"), "ect_lobe_complexity_std", "rosette_ECT1_iqr_std"), pool),
    Size = intersect(c(paste0(sz_raw_use, "_std"), "bas_blade_wid_q75_std", "bas_blade_wid_iqr_std"), pool),
    MarginBase = intersect(c("basal_cordate_index_std", "bas_bci_max_std", "solidity_std", "q25_solidity_std", "dissection_index_std", "margin_serration_index_std", "margin_tooth_acuteness_std", "base_angle_deg_std", "apex_angle_deg_std", "lamina_curvature_std", "aspect_ratio_std", "petiole_to_blade_ratio_std", "sinus_indentation_ratio_std", "lateral_lobe_count_std", "tooth_freq_per_cm_std", "abs_C1_med_std", "abs_B2_med_std", "within_rosette_efa_dispersion_std"), pool),
    Ontogeny = intersect(c("ontogeny_efa_slope_pc1_std", "ontogeny_ect_slope_pc1_std", "ontogeny_solidity_slope_std", "ontogeny_ar_slope_std", "ontogeny_mid_curvature_std", "heteroblasty_efa_distance_std", "heteroblasty_ect_distance_std", "basal_vs_cauline_solidity_delta_std", "cauline_solidity_med_std", "cauline_dissection_index_med_std", "auriculate_clasping_score_std"), ont_pool),
    Reproductive = intersect(c("log1p_capitulum_count_std", "involucre_height_mm_std", "phyllary_tip_melanism_l_std", "phyllary_tip_melanism_a_std", "corymb_span_mm_std", "corymb_flatness_ratio_std", "corymb_peduncle_spacing_mm_std"), pool),
    RootHabit = intersect(c("root_spread_ar_std", "stolon_bridge_score_std", "root_crown_width_mm_std", "root_branching_density_std"), pool),
    Vestiture = intersect(c("vest_wool_whiteness_idx_std", "vest_white_wool_frac_std", "axil_wool_gabor_aniso_std", "axil_wool_glcm_contrast_std"), pool),
    Micro_Organ = grep("^micro_.*_std$", pool, value = TRUE),
    Bench_Anatomy = grep("^bench_.*_std$", pool, value = TRUE)
  )
  blocks[lengths(blocks) >= 1L]
}

impute_matrix_iterative_pca_r <- function(X, ref_mask = NULL, max_iter = 6L, n_comp = 5L) {
  X <- as.matrix(X); storage.mode(X) <- "double"
  n <- nrow(X); p <- ncol(X)
  if (n == 0L || p == 0L || !any(!is.finite(X))) return(X)
  ref_i <- if (!is.null(ref_mask) && length(ref_mask) == n && sum(ref_mask, na.rm = TRUE) >= 6L) which(as.logical(ref_mask)) else seq_len(n)
  obs <- is.finite(X)
  mu <- vapply(seq_len(p), function(j) { v <- X[ref_i, j]; v <- v[is.finite(v)]; if (length(v) > 0L) mean(v) else 0.0 }, numeric(1L))
  sdv <- vapply(seq_len(p), function(j) { v <- X[ref_i, j]; v <- v[is.finite(v)]; s <- if (length(v) >= 2L) stats::sd(v) else 1.0; if (is.finite(s) && s > 1e-6) s else 1.0 }, numeric(1L))
  Z <- sweep(sweep(X, 2L, mu, "-"), 2L, sdv, "/")
  Z[!obs] <- 0.0
  k_use <- max(1L, min(as.integer(n_comp), p - 1L, length(ref_i) - 2L))
  if (p >= 3L && length(ref_i) >= 10L) {
    Z_ref <- Z[ref_i, , drop = FALSE]; obs_ref <- obs[ref_i, , drop = FALSE]
    V_rot <- NULL; d_reg <- NULL
    for (it in seq_len(as.integer(max_iter))) {
      sv <- tryCatch(svd(Z_ref, nu = k_use, nv = k_use), error = function(e) NULL)
      if (is.null(sv)) break
      # Regularized shrinkage of singular values (Josse & Husson 2012)
      sigma2 <- if (length(sv$d) > k_use) mean(sv$d[(k_use + 1L):length(sv$d)]^2) / max(1.0, nrow(Z_ref) - 1.0) else 0.0
      d_k <- sv$d[seq_len(k_use)]
      shrink <- pmax(0.0, 1.0 - (sigma2 * nrow(Z_ref)) / pmax(d_k^2, 1e-8))
      d_reg <- d_k * shrink; V_rot <- sv$v[, seq_len(k_use), drop = FALSE]
      Z_hat <- (sv$u[, seq_len(k_use), drop = FALSE] %*% diag(d_reg, nrow = k_use, ncol = k_use)) %*% t(V_rot)
      Z_ref[!obs_ref] <- Z_hat[!obs_ref]
    }
    Z[ref_i, ] <- Z_ref
    non_ref <- setdiff(seq_len(n), ref_i)
    if (length(non_ref) > 0L && !is.null(V_rot)) {
      Z_nr <- Z[non_ref, , drop = FALSE]; obs_nr <- obs[non_ref, , drop = FALSE]
      for (it2 in seq_len(3L)) {
        Z_nr_hat <- (Z_nr %*% V_rot) %*% t(V_rot)
        Z_nr[!obs_nr] <- Z_nr_hat[!obs_nr]
      }
      Z[non_ref, ] <- Z_nr
    }
  }
  X_imp <- sweep(sweep(Z, 2L, sdv, "*"), 2L, mu, "+")
  X_imp[obs] <- X[obs]
  X_imp
}

project_multiblock_mfa_gmm_space <- function(df, mfa_blocks, ref_mask, n_pcs = 6L) {
  if (is.null(mfa_blocks) || !is.list(mfa_blocks) || length(mfa_blocks) < 2L) return(NULL)
  n <- nrow(df); ref_i <- which(as.logical(ref_mask))
  if (length(ref_i) < 60L) return(NULL)
  n_pcs <- min(as.integer(n_pcs), max(3L, as.integer(floor(length(ref_i) / 15L))))
  blk_mats <- list(); used_cols <- character(0)
  for (bnm in names(mfa_blocks)) {
    bcols <- intersect(as.character(mfa_blocks[[bnm]]), names(df))
    if (length(bcols) == 0L) next
    Xb <- as.matrix(df[, bcols, drop = FALSE]); storage.mode(Xb) <- "double"
    Xb <- impute_matrix_iterative_pca_r(Xb, ref_mask = ref_mask, max_iter = 5L, n_comp = min(4L, ncol(Xb)))
    mu_b <- colMeans(Xb[ref_i, , drop = FALSE])
    sd_b <- apply(Xb[ref_i, , drop = FALSE], 2L, stats::sd)
    keep_b <- is.finite(sd_b) & (sd_b > 1e-6)
    if (!any(keep_b)) next
    Zb <- sweep(sweep(Xb[, keep_b, drop = FALSE], 2L, mu_b[keep_b], "-"), 2L, sd_b[keep_b], "/")
    sv1 <- tryCatch(svd(Zb[ref_i, , drop = FALSE], nu = 0L, nv = 0L)$d[1L], error = function(e) NA_real_)
    if (!is.finite(sv1) || sv1 <= 1e-8) next
    blk_mats[[bnm]] <- Zb / sv1
    used_cols <- c(used_cols, bcols[keep_b])
  }
  if (length(blk_mats) < 2L) return(NULL)
  Z_mfa <- do.call(cbind, blk_mats)
  sv_all <- tryCatch(svd(Z_mfa[ref_i, , drop = FALSE]), error = function(e) NULL)
  if (is.null(sv_all) || ncol(sv_all$v) < 2L) return(NULL)
  k_out <- max(2L, min(as.integer(n_pcs), ncol(sv_all$v), sum(sv_all$d > 1e-6)))
  scores <- Z_mfa %*% sv_all$v[, seq_len(k_out), drop = FALSE]
  # Normalize all MFA axes by scalar sd(MFA_PC1) to preserve Escofier-Pages singular value hierarchy
  sc_norm <- stats::sd(scores[ref_i, 1L])
  if (!is.finite(sc_norm) || sc_norm <= 1e-6) sc_norm <- 1.0
  scores <- scores / sc_norm
  colnames(scores) <- paste0("MFA_PC", seq_len(k_out))
  list(X_mfa = scores, block_names = names(blk_mats), used_cols = unique(used_cols), singular_values = sv_all$d[seq_len(k_out)])
}

run_step04_student_t_consensus <- function(X_core, max_k = 6L, seed = 42L) {
  fb <- list(ok = FALSE, student_t_gmm_k = NA_integer_, student_t_2dbic = NA_real_, delta_bic_prev = NA_real_, delta_bic_prev_by_k = NULL, nu1 = 60.0)
  if (identical(trimws(Sys.getenv("PLANTMATICS_SKIP_STEP04_PY_BRIDGE", unset = "")), "1")) return(fb)
  py_bin <- .resolve_step04_python_bin(); br_py <- "plantmatics/morphometrics/gmm_cda/step04_hgb_student_t_bridge.py"
  min_n_st <- max(45L, 8L * as.integer(ncol(X_core)))
  if (!nzchar(py_bin) || !file.exists(br_py) || nrow(X_core) < min_n_st || !requireNamespace("jsonlite", quietly = TRUE)) return(fb)
  td <- tempfile("s04_st_"); dir.create(td, recursive = TRUE, showWarnings = FALSE); on.exit(unlink(td, recursive = TRUE), add = TRUE)
  in_csv <- file.path(td, "x_core.csv"); out_js <- file.path(td, "st_out.json"); utils::write.csv(as.data.frame(X_core), in_csv, row.names = FALSE)
  rc <- tryCatch(system2(py_bin, c("-m", "plantmatics.morphometrics.gmm_cda.step04_hgb_student_t_bridge", "student_t", "--input-csv", in_csv, "--output-json", out_js, "--max-k", as.character(min(as.integer(max_k), 6L)), "--seed", as.character(as.integer(seed))), stdout = FALSE, stderr = FALSE), error = function(e) 1L)
  if (!identical(as.integer(rc), 0L) || !file.exists(out_js)) return(fb)
  parsed <- tryCatch(jsonlite::fromJSON(out_js), error = function(e) NULL)
  if (is.null(parsed) || is.null(parsed$student_t_gmm_k)) return(fb)
  nu1_v <- if (!is.null(parsed$nu1) && is.finite(suppressWarnings(as.numeric(parsed$nu1)))) as.numeric(parsed$nu1) else 60.0
  db_prev <- if (!is.null(parsed$delta_bic_prev) && is.finite(suppressWarnings(as.numeric(parsed$delta_bic_prev)))) as.numeric(parsed$delta_bic_prev) else NA_real_
  list(ok = TRUE, student_t_gmm_k = as.integer(parsed$student_t_gmm_k), student_t_2dbic = as.numeric(parsed$student_t_2dbic), delta_bic_prev = db_prev, delta_bic_prev_by_k = parsed$delta_bic_prev_by_k, nu1 = nu1_v)
}

apply_step04_hgb_multiorgan_companion <- function(df, cda_res, hgb_cols, core_cols, target_taxa, rep_dir = "outputs/reports", seed = 42L, cfg_v2 = load_step04_v2_config()) {
  if (identical(trimws(Sys.getenv("PLANTMATICS_SKIP_STEP04_PY_BRIDGE", unset = "")), "1")) return(cda_res)
  if (!isTRUE(cfg_v2$enable_hgb_multiorgan_bridge) || isTRUE(cda_res$is_intraspecific_mode)) return(cda_res)
  g_lvls <- if (!is.null(cda_res$post_probs) && !is.null(colnames(cda_res$post_probs))) colnames(cda_res$post_probs) else as.character(target_taxa)
  if (length(g_lvls) < 2L || sum(as.logical(cda_res$is_active), na.rm = TRUE) < 40L) return(cda_res)
  py_bin <- .resolve_step04_python_bin(); br_py <- "plantmatics/morphometrics/gmm_cda/step04_hgb_student_t_bridge.py"
  hgb_use <- unique(intersect(as.character(hgb_cols), names(df)))
  core_use <- unique(intersect(as.character(core_cols), names(df)))
  if (!nzchar(py_bin) || !file.exists(br_py) || length(hgb_use) < 4L || !requireNamespace("jsonlite", quietly = TRUE)) return(cda_res)
  n <- nrow(df); td <- tempfile("s04_hgb_"); dir.create(td, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)
  lat <- if ("decimalLatitude" %in% names(df)) suppressWarnings(as.numeric(df$decimalLatitude)) else rep(NA_real_, n)
  lon <- if ("decimalLongitude" %in% names(df)) suppressWarnings(as.numeric(df$decimalLongitude)) else rep(NA_real_, n)
  is_c <- if ("is_centroid_or_inst_coord" %in% names(df)) (!is.na(df$is_centroid_or_inst_coord) & as.logical(df$is_centroid_or_inst_coord)) else rep(FALSE, n)
  lat[is_c] <- NA_real_; lon[is_c] <- NA_real_
  sb_id <- ifelse(is.finite(lat) & is.finite(lon), sprintf("B_%.1f_%.1f", floor(lat * 2.0) / 2.0, floor(lon * 2.0) / 2.0), if ("population_deme_id" %in% names(df)) as.character(df$population_deme_id) else paste0("CAT_", seq_len(n)))
  inst_v <- if ("institutionCode" %in% names(df)) ifelse(is.na(df$institutionCode), "", trimws(as.character(df$institutionCode))) else rep("", n)
  st_w <- if (!is.null(cda_res$anchor_student_t_weight) && length(cda_res$anchor_student_t_weight) == n) suppressWarnings(as.numeric(cda_res$anchor_student_t_weight)) else if ("anchor_student_t_weight" %in% names(df)) suppressWarnings(as.numeric(df$anchor_student_t_weight)) else rep(1.0, n)
  st_w[!is.finite(st_w) | st_w <= 0] <- 1.0
  eff_w <- (if (!is.null(cda_res$authority_weight)) as.numeric(cda_res$authority_weight) else rep(1.0, n)) * (if ("spatial_balance_weight" %in% names(df)) suppressWarnings(as.numeric(df$spatial_balance_weight)) else rep(1.0, n)) * st_w
  eff_w[!is.finite(eff_w) | eff_w <= 0] <- 1.0
  rg_pay <- if ("regional_group" %in% names(df)) ifelse(is.na(df$regional_group), "", trimws(as.character(df$regional_group))) else rep("", n)
  rg_pay[is_c] <- ""
  fid_pay <- if (!is.null(cda_res$oof_fold_id) && length(cda_res$oof_fold_id) == n) as.integer(cda_res$oof_fold_id) else rep(-1L, n)
  exs_pay <- if ("exsiccatae_key" %in% names(df)) ifelse(is.na(df$exsiccatae_key), "", trimws(as.character(df$exsiccatae_key))) else rep("", n)
  cat_pay <- if ("catalogNumber" %in% names(df)) ifelse(is.na(df$catalogNumber), "", trimws(as.character(df$catalogNumber))) else rep("", n)
  pay <- data.frame(is_active = as.logical(cda_res$is_active), species_standardized = as.character(df$species_standardized), eff_weight = eff_w, institutionCode = inst_v, regional_group = rg_pay, spatial_block_id = sb_id, fold_id = fid_pay, exsiccatae_key = exs_pay, catalogNumber = cat_pay, stringsAsFactors = FALSE)
  raw_vis <- attr(df, "raw_pre_eb_visual_std"); use_fold_eb <- FALSE
  for (cl in unique(c(hgb_use, core_use))) {
    if (is.list(raw_vis) && (cl %in% names(raw_vis)) && length(raw_vis[[cl]]) == n) { pay[[cl]] <- as.numeric(raw_vis[[cl]]); use_fold_eb <- TRUE }
    else pay[[cl]] <- suppressWarnings(as.numeric(df[[cl]]))
  }
  lda_src <- cda_res$post_probs
  if (!is.null(cda_res$oof_post_probs) && is.matrix(cda_res$oof_post_probs) && identical(dim(cda_res$oof_post_probs), dim(lda_src))) {
    ai_m <- which(as.logical(cda_res$is_active))
    ok_oof <- ai_m[apply(cda_res$oof_post_probs[ai_m, , drop = FALSE], 1L, function(r) all(is.finite(r)) && sum(r) > 0.5)]
    if (length(ok_oof) > 0L) lda_src[ok_oof, ] <- cda_res$oof_post_probs[ok_oof, , drop = FALSE]
  }
  if (!is.null(lda_src) && ncol(lda_src) == length(g_lvls)) for (k in seq_along(g_lvls)) pay[[paste0("lda_p_", k - 1L)]] <- round(as.numeric(lda_src[, k]), 6)
  in_csv <- file.path(td, "hgb_in.csv"); meta_js <- file.path(td, "meta.json"); out_csv <- file.path(td, "hgb_out.csv"); sum_js <- file.path(td, "sum.json")
  bench_csv <- if (!is.null(rep_dir) && nzchar(rep_dir)) file.path(rep_dir, "morph_cv_loio_benchmark.csv") else ""
  if (nzchar(bench_csv)) dir.create(dirname(bench_csv), recursive = TRUE, showWarnings = FALSE)
  if (requireNamespace("data.table", quietly = TRUE)) data.table::fwrite(pay, in_csv, na = "") else utils::write.csv(pay, in_csv, row.names = FALSE, na = "")
  eff_alpha <- if (identical(trimws(Sys.getenv("PLANTMATICS_STAGE2_UNIFORM_PRIOR", unset = "")), "1")) 0.0 else cfg_v2$cda_prior_tempering_alpha
  lda_pas_alpha <- if (!is.null(cda_res$prior_alpha_passive) && is.finite(cda_res$prior_alpha_passive)) as.numeric(cda_res$prior_alpha_passive) else eff_alpha
  meta_obj <- list(classes = I(as.character(g_lvls)), hgb_cols = I(as.character(hgb_use)), core_cols = I(as.character(if (length(core_use) >= 2L) core_use else hgb_use)), vis_cols = I(as.character(hgb_use[is_step04_visual_batch_trait(hgb_use)])), eb_already_applied = !use_fold_eb, prior_alpha = eff_alpha, lda_active_alpha = 0.0, lda_passive_alpha = lda_pas_alpha, seed = as.integer(seed), hgb_blend_weight = 0.65, rare_taxon_n_max = 100L)
  jsonlite::write_json(meta_obj, meta_js, auto_unbox = TRUE)
  cmd_args <- c("-m", "plantmatics.morphometrics.gmm_cda.step04_hgb_student_t_bridge", "classify", "--input-csv", in_csv, "--meta-json", meta_js, "--output-csv", out_csv, "--summary-json", sum_js)
  if (nzchar(bench_csv)) cmd_args <- c(cmd_args, "--benchmark-csv", bench_csv)
  rc <- tryCatch(system2(py_bin, cmd_args, stdout = FALSE, stderr = FALSE), error = function(e) 1L)
  if (!identical(as.integer(rc), 0L) || !file.exists(out_csv)) return(cda_res)
  out_h <- if (requireNamespace("data.table", quietly = TRUE)) as.data.frame(data.table::fread(out_csv, data.table = FALSE, showProgress = FALSE)) else utils::read.csv(out_csv, stringsAsFactors = FALSE)
  if (nrow(out_h) != n) return(cda_res)
  sum_h <- if (file.exists(sum_js)) tryCatch(jsonlite::fromJSON(sum_js), error = function(e) list()) else list()
  P_ens <- as.matrix(out_h[, paste0("ens_p_", seq_along(g_lvls) - 1L), drop = FALSE]); colnames(P_ens) <- g_lvls
  oof_c_nms <- paste0("oof_ens_p_", seq_along(g_lvls) - 1L); pf_c_nms <- paste0("pf_p_", seq_along(g_lvls) - 1L)
  P_oof_ens <- if (all(oof_c_nms %in% names(out_h))) { m_o <- as.matrix(out_h[, oof_c_nms, drop = FALSE]); colnames(m_o) <- g_lvls; m_o } else NULL
  P_pf <- if (all(pf_c_nms %in% names(out_h))) { m_p <- as.matrix(out_h[, pf_c_nms, drop = FALSE]); colnames(m_p) <- g_lvls; m_p } else NULL
  top1 <- max.col(P_ens, ties.method = "first"); p1 <- P_ens[cbind(seq_len(n), top1)]
  P2 <- P_ens; P2[cbind(seq_len(n), top1)] <- -Inf; top2 <- max.col(P2, ties.method = "first"); p2 <- P_ens[cbind(seq_len(n), top2)]
  lin_pred <- as.character(cda_res$predicted_taxon); lin_prob <- as.numeric(cda_res$posterior_prob)
  if (!is.null(lda_src) && is.matrix(lda_src) && nrow(lda_src) == n && ncol(lda_src) == length(g_lvls)) {
    ok_l <- apply(lda_src, 1L, function(r) all(is.finite(r)) && sum(r) > 0.5)
    if (any(ok_l)) { lt <- max.col(lda_src[ok_l, , drop = FALSE], ties.method = "first"); lin_pred[ok_l] <- g_lvls[lt]; lin_prob[ok_l] <- lda_src[cbind(which(ok_l), lt)] }
  }
  cda_res$linear_cda_predicted_taxon <- lin_pred; cda_res$linear_cda_posterior_prob <- lin_prob
  cda_res$post_probs <- P_ens; cda_res$predicted_taxon <- g_lvls[top1]; cda_res$posterior_prob <- p1
  cda_res$second_taxon <- g_lvls[top2]; cda_res$second_posterior_prob <- p2; cda_res$posterior_margin <- p1 - p2
  if (exists(".recompute_unified_oof_audit_metrics", mode = "function")) cda_res <- .recompute_unified_oof_audit_metrics(df, cda_res, P_ens, P_oof_ens = P_oof_ens, P_pf = P_pf)
  unproj <- if (!is.null(cda_res$shared_subspace) && !is.null(cda_res$shared_subspace$no_efa_idx) && !is.null(cda_res$shared_subspace$obs_counts)) intersect(cda_res$shared_subspace$no_efa_idx, which(cda_res$shared_subspace$obs_counts < 2L)) else integer(0)
  cda_res$hgb_predicted_taxon <- as.character(out_h$hgb_predicted_taxon); cda_res$hgb_posterior_prob <- as.numeric(out_h$hgb_posterior_prob)
  if ("pf_hgb_predicted_taxon" %in% names(out_h)) { cda_res$pf_hgb_predicted_taxon <- as.character(out_h$pf_hgb_predicted_taxon); cda_res$pf_hgb_posterior_prob <- as.numeric(out_h$pf_hgb_posterior_prob) }
  if ("pf_lda_predicted_taxon" %in% names(out_h)) { cda_res$pf_lda_predicted_taxon <- as.character(out_h$pf_lda_predicted_taxon); cda_res$pf_lda_posterior_prob <- as.numeric(out_h$pf_lda_posterior_prob) }
  cda_res$complex_local_taxon <- as.character(out_h$complex_local_taxon); cda_res$rare_taxon_lr_alert <- as.integer(out_h$rare_taxon_lr_alert); cda_res$rare_taxon_lr_score <- as.numeric(out_h$rare_taxon_lr_score)
  if (length(unproj) > 0L) { for (cn_u in c("predicted_taxon", "second_taxon", "linear_cda_predicted_taxon", "hgb_predicted_taxon", "pf_hgb_predicted_taxon", "pf_lda_predicted_taxon", "complex_local_taxon")) if (!is.null(cda_res[[cn_u]])) cda_res[[cn_u]][unproj] <- NA_character_; for (nm_u in c("posterior_prob", "second_posterior_prob", "posterior_margin", "oof_posterior_prob", "linear_cda_posterior_prob", "hgb_posterior_prob", "pf_hgb_posterior_prob", "pf_lda_posterior_prob", "rare_taxon_lr_score")) if (!is.null(cda_res[[nm_u]])) cda_res[[nm_u]][unproj] <- NA_real_; cda_res$rare_taxon_lr_alert[unproj] <- NA_integer_ }
  cda_res$morph_spatial_cv_acc <- if (!is.null(sum_h$morph_spatial_cv_acc)) as.numeric(sum_h$morph_spatial_cv_acc) else NA_real_; cda_res$morph_loio_cv_acc <- if (!is.null(sum_h$morph_loio_cv_acc)) as.numeric(sum_h$morph_loio_cv_acc) else NA_real_
  message(sprintf("[Step 04 Hybrid HGB+RDA Companion] Spatial-Block CV Acc = %.4f (Bal=%.4f, MacroF1=%.4f) | LOIO CV Acc = %s | Rare-Taxon LR Alerts = %d", as.numeric(sum_h$morph_spatial_cv_acc), as.numeric(sum_h$morph_spatial_bal_acc), as.numeric(sum_h$morph_spatial_macro_f1), if (!is.null(sum_h$morph_loio_cv_acc) && is.finite(as.numeric(sum_h$morph_loio_cv_acc))) sprintf("%.4f", as.numeric(sum_h$morph_loio_cv_acc)) else "NA", as.integer(sum_h$n_rare_alerts)))
  cda_res
}

attach_step04_v2_audit_cols <- function(df, cda_res, gmm_res = NULL) {
  n <- nrow(df)
  if (!is.null(cda_res$linear_cda_predicted_taxon) && length(cda_res$linear_cda_predicted_taxon) == n) df$linear_cda_predicted_taxon <- as.character(cda_res$linear_cda_predicted_taxon)
  if (!is.null(cda_res$linear_cda_posterior_prob) && length(cda_res$linear_cda_posterior_prob) == n) df$linear_cda_posterior_prob <- round(as.numeric(cda_res$linear_cda_posterior_prob), 4)
  if (!is.null(cda_res$hgb_predicted_taxon) && length(cda_res$hgb_predicted_taxon) == n) df$hgb_predicted_taxon <- as.character(cda_res$hgb_predicted_taxon)
  if (!is.null(cda_res$hgb_posterior_prob) && length(cda_res$hgb_posterior_prob) == n) df$hgb_posterior_prob <- round(as.numeric(cda_res$hgb_posterior_prob), 4)
  if (!is.null(cda_res$complex_local_taxon) && length(cda_res$complex_local_taxon) == n) df$complex_local_taxon <- as.character(cda_res$complex_local_taxon)
  if (!is.null(cda_res$rare_taxon_lr_alert) && length(cda_res$rare_taxon_lr_alert) == n) df$rare_taxon_lr_alert <- as.integer(cda_res$rare_taxon_lr_alert)
  if (!is.null(cda_res$rare_taxon_lr_score) && length(cda_res$rare_taxon_lr_score) == n) df$rare_taxon_lr_score <- round(as.numeric(cda_res$rare_taxon_lr_score), 4)
  if (!is.null(cda_res$morph_spatial_cv_acc) && is.finite(cda_res$morph_spatial_cv_acc)) df$morph_spatial_cv_acc <- round(as.numeric(cda_res$morph_spatial_cv_acc), 4)
  if (!is.null(cda_res$morph_loio_cv_acc) && is.finite(cda_res$morph_loio_cv_acc)) df$morph_loio_cv_acc <- round(as.numeric(cda_res$morph_loio_cv_acc), 4)
  if (!is.null(gmm_res) && !is.null(gmm_res$student_t_gmm_k) && is.finite(gmm_res$student_t_gmm_k)) df$student_t_gmm_k <- as.integer(gmm_res$student_t_gmm_k)
  if (!is.null(gmm_res) && !is.null(gmm_res$student_t_2dbic) && is.finite(gmm_res$student_t_2dbic)) df$student_t_2dbic <- round(as.numeric(gmm_res$student_t_2dbic), 3)
  df
}
