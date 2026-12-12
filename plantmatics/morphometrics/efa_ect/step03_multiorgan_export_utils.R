# ==============================================================================
# Module: plantmatics/morphometrics/efa_ect/step03_multiorgan_export_utils.R
# Step 03 multi-organ OTU trait aggregation:
#   - DPI-free physical log_centsize_mm guardrail (verified against area_mm2)
#   - Universal vegetative rosette size (total_basal_leaf_length_mm, rosette_span_mm)
#   - Sheet-paired cauline/heteroblasty backfill across co-mounted shoots
#   - Pre-symmetrization asymmetry magnitudes & Tier 2 organ medians.
# Pure POSIX ERE compliant.
# ==============================================================================

STEP03_VEST_AND_MARGIN_COLS <- c(
  "auriculate_clasping_score", "sinus_indentation_ratio", "lateral_lobe_count",
  "tooth_freq_per_cm", "vest_gabor_aniso", "vest_gabor_fine", "vest_glcm_dissim",
  "vest_glcm_contrast", "vest_glcm_homog", "vest_lbp3_entropy", "vest_lap_hf_energy",
  "vest_chroma_med", "vest_white_wool_frac", "vest_wool_whiteness_idx"
)

STEP03_SHEET_ORGAN_COLS <- c(
  "root_spread_ar", "stolon_bridge_score", "root_crown_width_mm",
  "root_branching_density", "axil_wool_gabor_aniso", "axil_wool_glcm_contrast",
  "phyllary_tip_melanism_l",
  "phyllary_tip_melanism_a", "phyllary_glcm_contrast", "corymb_span_mm",
  "corymb_flatness_ratio", "corymb_peduncle_spacing_mm"
)

.s03_safe_iqr <- function(x) {
  xf <- x[is.finite(x)]
  if (length(xf) < 2L) return(NA_real_)
  q <- as.numeric(stats::quantile(xf, probs = c(0.25, 0.75), na.rm = TRUE, names = FALSE))
  round(max(0.0, q[2L] - q[1L]), 4)
}

.s03_safe_q75 <- function(x) {
  xf <- x[is.finite(x)]
  if (length(xf) == 0L) return(NA_real_)
  round(as.numeric(stats::quantile(xf, probs = 0.75, na.rm = TRUE, names = FALSE)), 4)
}

.s03_safe_med <- function(x, digits = 4L) {
  xf <- x[is.finite(x)]
  if (length(xf) == 0L) return(NA_real_)
  round(stats::median(xf), digits)
}

compute_clean_physical_log_centsize_mm <- function(df) {
  n <- nrow(df)
  if (n == 0L) return(numeric(0))
  cal_ok <- if ("is_calibrated_mm" %in% names(df)) (!is.na(df$is_calibrated_mm) & as.logical(df$is_calibrated_mm)) else rep(FALSE, n)
  if ("scale_source" %in% names(df)) {
    ss <- tolower(trimws(as.character(df$scale_source)))
    cal_ok <- cal_ok & !(ss %in% c("mp_estimated", "predicted_from_megapixels", "tick_lattice_unboxed", "uncalibrated"))
  }
  amm2 <- if ("area_mm2" %in% names(df)) suppressWarnings(as.numeric(df$area_mm2)) else rep(NA_real_, n)
  bl <- if ("blade_length_mm" %in% names(df)) suppressWarnings(as.numeric(df$blade_length_mm)) else rep(NA_real_, n)
  bw <- if ("blade_width_mm" %in% names(df)) suppressWarnings(as.numeric(df$blade_width_mm)) else rep(NA_real_, n)
  out <- rep(NA_real_, n)
  ok_a <- cal_ok & is.finite(amm2) & (amm2 > 1e-4)
  out[ok_a] <- round(0.5 * log10(amm2[ok_a]), 6)
  ok_fb <- !ok_a & cal_ok & is.finite(bl) & (bl > 1e-3) & is.finite(bw) & (bw > 1e-3)
  out[ok_fb] <- round(0.5 * log10(bl[ok_fb] * bw[ok_fb]), 6)
  out
}

.backfill_sheet_paired_cauline_traits <- function(specimen_df) {
  if (is.null(specimen_df) || nrow(specimen_df) < 2L || !("catalogNumber" %in% names(specimen_df))) return(specimen_df)
  cats <- trimws(as.character(specimen_df$catalogNumber))
  dup_cats <- unique(cats[duplicated(cats)])
  if (length(dup_cats) == 0L) return(specimen_df)
  mts <- if ("morph_tier_source" %in% names(specimen_df)) as.character(specimen_df$morph_tier_source) else rep("Basal_Rosette", nrow(specimen_df))
  cau_cols <- intersect(c("Cauline_PC1", "Cauline_PC2", "Cauline_PC3", "Cauline_ECT_PC1", "Cauline_ECT_PC2",
                          "cauline_solidity_med", "cauline_dissection_index_med", "cauline_aspect_ratio_med",
                          "cauline_blade_length_mm", "cauline_ect_lobe_complexity"), names(specimen_df))
  for (ct in dup_cats) {
    ir <- which(cats == ct)
    bas_r <- ir[is.na(mts[ir]) | !(mts[ir] %in% c("Cauline_Only_Fallback", "Transitional_Passive"))]
    cau_r <- ir[!is.na(mts[ir]) & mts[ir] == "Cauline_Only_Fallback"]
    if (length(bas_r) == 0L) next
    # Donor can be an explicit Cauline_Only_Fallback shoot (using its own solidity/PCs when cauline_* is NA) or sibling with cauline leaves
    for (br in bas_r) {
      for (cc in cau_cols) {
        if (!is.finite(suppressWarnings(as.numeric(specimen_df[[cc]][br])))) {
          dv <- suppressWarnings(as.numeric(specimen_df[[cc]][ir]))
          if (!any(is.finite(dv)) && length(cau_r) > 0L) {
            fb_map <- c(cauline_solidity_med = "solidity", cauline_dissection_index_med = "dissection_index",
                        cauline_aspect_ratio_med = "aspect_ratio", cauline_blade_length_mm = "blade_length_mm",
                        cauline_ect_lobe_complexity = "ect_lobe_complexity", Cauline_ECT_PC1 = "ECT_PC1", Cauline_ECT_PC2 = "ECT_PC2")
            if (cc %in% names(fb_map) && fb_map[[cc]] %in% names(specimen_df)) dv <- suppressWarnings(as.numeric(specimen_df[[fb_map[[cc]]]][cau_r]))
          }
          if (any(is.finite(dv))) specimen_df[[cc]][br] <- round(stats::median(dv[is.finite(dv)]), 4)
        }
      }
      if ("basal_vs_cauline_solidity_delta" %in% names(specimen_df) && !is.finite(suppressWarnings(as.numeric(specimen_df$basal_vs_cauline_solidity_delta[br])))) {
        bs <- suppressWarnings(as.numeric(specimen_df$solidity[br])); cs <- suppressWarnings(as.numeric(specimen_df$cauline_solidity_med[br]))
        if (is.finite(bs) && is.finite(cs)) specimen_df$basal_vs_cauline_solidity_delta[br] <- round(bs - cs, 4)
      }
      if ("basal_vs_cauline_length_ratio" %in% names(specimen_df) && !is.finite(suppressWarnings(as.numeric(specimen_df$basal_vs_cauline_length_ratio[br])))) {
        bl <- suppressWarnings(as.numeric(specimen_df$blade_length_mm[br])); cl <- suppressWarnings(as.numeric(specimen_df$cauline_blade_length_mm[br]))
        if (is.finite(bl) && is.finite(cl) && cl > 0.5) specimen_df$basal_vs_cauline_length_ratio[br] <- round(bl / cl, 4)
      }
    }
  }
  specimen_df
}

augment_step03_multiorgan_otu_traits <- function(specimen_df, leaf_df) {
  if (is.null(specimen_df) || nrow(specimen_df) == 0L) return(specimen_df)
  n_s <- nrow(specimen_df)
  specimen_df$log_centsize_mm <- compute_clean_physical_log_centsize_mm(specimen_df)
  if (is.null(leaf_df) || nrow(leaf_df) == 0L) return(specimen_df)

  pid_fn <- function(d) if ("plant_individual_id" %in% names(d)) { v <- suppressWarnings(as.integer(d$plant_individual_id)); v[is.na(v)] <- 0L; v } else rep(0L, nrow(d))
  l_keys <- paste(trimws(as.character(leaf_df$catalogNumber)), pid_fn(leaf_df), sep = "__")
  s_keys <- paste(trimws(as.character(specimen_df$catalogNumber)), pid_fn(specimen_df), sep = "__")
  grp_map <- split(seq_len(nrow(leaf_df)), l_keys)

  lz_l <- if ("leaf_zone" %in% names(leaf_df)) tolower(trimws(as.character(leaf_df$leaf_zone))) else rep("basal", nrow(leaf_df))
  out_l <- if ("is_contour_outlier" %in% names(leaf_df)) (!is.na(leaf_df$is_contour_outlier) & as.logical(leaf_df$is_contour_outlier)) else rep(FALSE, nrow(leaf_df))
  typ_l <- if ("is_type_specimen" %in% names(leaf_df)) (!is.na(leaf_df$is_type_specimen) & as.logical(leaf_df$is_type_specimen)) else rep(FALSE, nrow(leaf_df))
  cal_l <- if ("is_calibrated_mm" %in% names(leaf_df)) (!is.na(leaf_df$is_calibrated_mm) & as.logical(leaf_df$is_calibrated_mm)) else rep(FALSE, nrow(leaf_df))
  if ("scale_source" %in% names(leaf_df)) {
    ssl <- tolower(trimws(as.character(leaf_df$scale_source)))
    cal_l <- cal_l & !(ssl %in% c("mp_estimated", "predicted_from_megapixels", "tick_lattice_unboxed", "uncalibrated"))
  }

  pull_l <- function(cn) if (cn %in% names(leaf_df)) suppressWarnings(as.numeric(leaf_df[[cn]])) else NULL
  c1_v <- pull_l("C1"); b2_v <- pull_l("B2")
  bw_v <- pull_l("blade_width_mm"); if (!is.null(bw_v)) bw_v[!cal_l] <- NA_real_
  bl_v <- pull_l("blade_length_mm"); if (!is.null(bl_v)) bl_v[!cal_l] <- NA_real_
  pl_v <- pull_l("petiole_length_mm"); if (!is.null(pl_v)) pl_v[!cal_l] <- NA_real_
  ppm_v <- pull_l("pixels_per_mm"); if (!is.null(ppm_v)) ppm_v[!cal_l | ppm_v <= 0] <- NA_real_
  bx1_v <- pull_l("bbox_x1"); by1_v <- pull_l("bbox_y1"); bx2_v <- pull_l("bbox_x2"); by2_v <- pull_l("bbox_y2")
  bci_v <- pull_l("basal_cordate_index"); ect1_v <- pull_l("ECT_PC1")

  cal_gated_t2 <- c("root_crown_width_mm", "corymb_span_mm", "corymb_peduncle_spacing_mm", "tooth_freq_per_cm")
  vm_present <- intersect(STEP03_VEST_AND_MARGIN_COLS, names(leaf_df))
  vm_vecs <- stats::setNames(lapply(vm_present, function(cn) { v <- pull_l(cn); if (cn %in% cal_gated_t2) v[!cal_l] <- NA_real_; v }), vm_present)
  so_present <- intersect(STEP03_SHEET_ORGAN_COLS, names(leaf_df))
  so_vecs <- stats::setNames(lapply(so_present, function(cn) { v <- pull_l(cn); if (cn %in% cal_gated_t2) v[!cal_l] <- NA_real_; v }), so_present)
  mts_s <- if ("morph_tier_source" %in% names(specimen_df)) as.character(specimen_df$morph_tier_source) else rep("Basal_Rosette", n_s)
  out_cols <- c("abs_C1_med", "abs_B2_med", "bas_blade_wid_q75", "bas_blade_wid_iqr", "total_basal_leaf_length_mm", "rosette_span_mm", "bas_bci_max", "rosette_ECT1_iqr", vm_present, so_present)
  eval_s03_chunk <- function(s_idx) {
    m <- length(s_idx); mat <- matrix(NA_real_, nrow = m, ncol = length(out_cols), dimnames = list(NULL, out_cols))
    for (k in seq_len(m)) {
      i <- s_idx[k]; idx <- grp_map[[s_keys[i]]]; if (length(idx) == 0L) next
      for (sc in so_present) mat[k, sc] <- .s03_safe_med(so_vecs[[sc]][idx], 4L)
      ko <- !(out_l[idx] & !typ_l[idx]); if (any(ko)) idx <- idx[ko]
      bas_idx <- idx[is.na(lz_l[idx]) | lz_l[idx] == "basal"]
      cau_idx <- idx[!is.na(lz_l[idx]) & lz_l[idx] == "cauline"]
      has_bas <- (length(bas_idx) > 0L) && (is.na(mts_s[i]) || mts_s[i] != "Cauline_Only_Fallback")
      if (has_bas) {
        if (!is.null(c1_v)) mat[k, "abs_C1_med"] <- .s03_safe_med(abs(c1_v[bas_idx]), 6L)
        if (!is.null(b2_v)) mat[k, "abs_B2_med"] <- .s03_safe_med(abs(b2_v[bas_idx]), 6L)
        if (!is.null(bw_v)) { mat[k, "bas_blade_wid_q75"] <- .s03_safe_q75(bw_v[bas_idx]); mat[k, "bas_blade_wid_iqr"] <- .s03_safe_iqr(bw_v[bas_idx]) }
        if (!is.null(bl_v)) {
          pet_add <- if (!is.null(pl_v)) ifelse(is.finite(pl_v[bas_idx]) & pl_v[bas_idx] > 0, pl_v[bas_idx], 0.0) else 0.0
          tb_i <- .s03_safe_q75(bl_v[bas_idx] + pet_add); mat[k, "total_basal_leaf_length_mm"] <- tb_i
          if (is.finite(tb_i)) {
            rs_i <- NA_real_
            if (length(bas_idx) >= 2L && !is.null(bx1_v) && !is.null(bx2_v) && !is.null(by1_v) && !is.null(by2_v) && !is.null(ppm_v)) {
              ok_b <- is.finite(bx1_v[bas_idx]) & is.finite(bx2_v[bas_idx]) & is.finite(by1_v[bas_idx]) & is.finite(by2_v[bas_idx]) & is.finite(ppm_v[bas_idx])
              if (sum(ok_b) >= 2L) {
                bi <- bas_idx[ok_b]; raw_sp <- sqrt((max(bx2_v[bi]) - min(bx1_v[bi]))^2 + (max(by2_v[bi]) - min(by1_v[bi]))^2) / stats::median(ppm_v[bi])
                rs_i <- round(min(max(raw_sp, tb_i), 2.5 * tb_i), 3)
              }
            }
            mat[k, "rosette_span_mm"] <- if (is.finite(rs_i)) rs_i else round(1.65 * tb_i, 3)
          }
        }
        if (!is.null(bci_v)) { bf <- bci_v[bas_idx]; bf <- bf[is.finite(bf)]; if (length(bf) > 0L) mat[k, "bas_bci_max"] <- round(max(bf), 4) }
        if (!is.null(ect1_v)) mat[k, "rosette_ECT1_iqr"] <- .s03_safe_iqr(ect1_v[bas_idx])
      }
      for (vc in vm_present) {
        if (identical(vc, "auriculate_clasping_score")) {
          if (length(cau_idx) > 0L) mat[k, vc] <- .s03_safe_med(vm_vecs[[vc]][cau_idx], 4L)
        } else if (has_bas) {
          mat[k, vc] <- .s03_safe_med(vm_vecs[[vc]][bas_idx], 4L)
        }
      }
    }
    mat
  }
  n_w_mo <- if (n_s >= 256L && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(64L, ceiling(n_s / 128L)) else 1L
  res_mat <- if (n_w_mo > 1L && exists("plantmatics_par_lapply", mode = "function")) do.call(rbind, plantmatics_par_lapply(parallel::splitIndices(n_s, min(n_s, n_w_mo)), eval_s03_chunk, mc.cores = n_w_mo, mc.preschedule = FALSE)) else eval_s03_chunk(seq_len(n_s))
  for (oc in out_cols) specimen_df[[oc]] <- as.numeric(res_mat[, oc])
  if (!exists("enrich_step03_vestiture_from_all_leaves_r", mode = "function") && exists("plantmatics_source_once", mode = "function")) {
    plantmatics_source_once("plantmatics/morphometrics/efa_ect/step03_vestiture_pool_utils.R", "enrich_step03_vestiture_from_all_leaves_r")
  }
  if (exists("enrich_step03_vestiture_from_all_leaves_r", mode = "function")) {
    specimen_df <- enrich_step03_vestiture_from_all_leaves_r(specimen_df)
  }
  .backfill_sheet_paired_cauline_traits(specimen_df)
}
