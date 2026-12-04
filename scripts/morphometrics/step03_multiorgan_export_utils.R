# ==============================================================================
# Module: scripts/morphometrics/step03_multiorgan_export_utils.R
# Step 03 multi-organ OTU trait aggregation:
#   - DPI-free physical log_centsize_mm guardrail (verified against area_mm2)
#   - Pre-symmetrization asymmetry magnitudes (abs_C1_med, abs_B2_med)
#   - Low-batch within-rosette quantile & dispersion summaries
#   - OTU medians for Tier 2 vestiture texture, auriculate clasping, sinus/lobe,
#     root/rhizome habit, stem-axil wool, ray-corona, phyllary, and corymb traits.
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
  cal_ok <- if ("is_calibrated_mm" %in% names(df)) {
    !is.na(df$is_calibrated_mm) & as.logical(df$is_calibrated_mm)
  } else {
    rep(FALSE, n)
  }
  if ("scale_source" %in% names(df)) {
    ss <- tolower(trimws(as.character(df$scale_source)))
    cal_ok <- cal_ok & !(ss %in% c("mp_estimated", "predicted_from_megapixels", "tick_lattice_unboxed", "uncalibrated"))
  }
  amm2 <- if ("area_mm2" %in% names(df)) suppressWarnings(as.numeric(df$area_mm2)) else rep(NA_real_, n)
  bl <- if ("blade_length_mm" %in% names(df)) suppressWarnings(as.numeric(df$blade_length_mm)) else rep(NA_real_, n)
  bw <- if ("blade_width_mm" %in% names(df)) suppressWarnings(as.numeric(df$blade_width_mm)) else rep(NA_real_, n)
  # Physical area_mm2 is always unscaled to native pixels/mm and has inst_partial_eta2 = 0.0105.
  # 0.5 * log10(area_mm2) scales linearly with log10(centroid_size_mm) with zero work_scale DPI bias.
  out <- rep(NA_real_, n)
  ok_a <- cal_ok & is.finite(amm2) & (amm2 > 1e-4)
  out[ok_a] <- round(0.5 * log10(amm2[ok_a]), 6)
  ok_fb <- !ok_a & cal_ok & is.finite(bl) & (bl > 1e-3) & is.finite(bw) & (bw > 1e-3)
  out[ok_fb] <- round(0.5 * log10(bl[ok_fb] * bw[ok_fb]), 6)
  out
}

augment_step03_multiorgan_otu_traits <- function(specimen_df, leaf_df) {
  if (is.null(specimen_df) || nrow(specimen_df) == 0L) return(specimen_df)
  n_s <- nrow(specimen_df)
  specimen_df$log_centsize_mm <- compute_clean_physical_log_centsize_mm(specimen_df)
  if (is.null(leaf_df) || nrow(leaf_df) == 0L) return(specimen_df)

  pid_fn <- function(d) {
    if ("plant_individual_id" %in% names(d)) {
      v <- suppressWarnings(as.integer(d$plant_individual_id))
      v[is.na(v)] <- 0L
      v
    } else rep(0L, nrow(d))
  }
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
  bci_v <- pull_l("basal_cordate_index")
  ect1_v <- pull_l("ECT_PC1")

  # Prepare output columns
  abs_c1 <- rep(NA_real_, n_s); abs_b2 <- rep(NA_real_, n_s)
  bw_q75 <- rep(NA_real_, n_s); bw_iqr <- rep(NA_real_, n_s)
  bci_max <- rep(NA_real_, n_s); ect1_iqr <- rep(NA_real_, n_s)

  cal_gated_t2 <- c("root_crown_width_mm", "corymb_span_mm", "corymb_peduncle_spacing_mm", "tooth_freq_per_cm")
  vm_present <- intersect(STEP03_VEST_AND_MARGIN_COLS, names(leaf_df))
  vm_vecs <- stats::setNames(lapply(vm_present, function(cn) { v <- pull_l(cn); if (cn %in% cal_gated_t2) v[!cal_l] <- NA_real_; v }), vm_present)
  vm_out <- lapply(vm_present, function(x) rep(NA_real_, n_s))
  names(vm_out) <- vm_present

  so_present <- intersect(STEP03_SHEET_ORGAN_COLS, names(leaf_df))
  so_vecs <- stats::setNames(lapply(so_present, function(cn) { v <- pull_l(cn); if (cn %in% cal_gated_t2) v[!cal_l] <- NA_real_; v }), so_present)
  so_out <- lapply(so_present, function(x) rep(NA_real_, n_s))
  names(so_out) <- so_present

  for (i in seq_len(n_s)) {
    idx <- grp_map[[s_keys[i]]]
    if (length(idx) == 0L) next
    # Propagate individual/sheet-level root & corymb descriptors across all leaves of OTU
    for (sc in so_present) {
      sv <- so_vecs[[sc]][idx]
      so_out[[sc]][i] <- .s03_safe_med(sv, 4L)
    }
    ko <- !(out_l[idx] & !typ_l[idx])
    if (any(ko)) idx <- idx[ko]
    bas_idx <- idx[is.na(lz_l[idx]) | lz_l[idx] == "basal"]
    cau_idx <- idx[!is.na(lz_l[idx]) & lz_l[idx] == "cauline"]
    use_idx <- if (length(bas_idx) > 0L) bas_idx else idx

    if (!is.null(c1_v)) abs_c1[i] <- .s03_safe_med(abs(c1_v[use_idx]), 6L)
    if (!is.null(b2_v)) abs_b2[i] <- .s03_safe_med(abs(b2_v[use_idx]), 6L)
    if (!is.null(bw_v)) {
      bw_q75[i] <- .s03_safe_q75(bw_v[use_idx])
      bw_iqr[i] <- .s03_safe_iqr(bw_v[use_idx])
    }
    if (!is.null(bci_v)) {
      bf <- bci_v[use_idx]; bf <- bf[is.finite(bf)]
      if (length(bf) > 0L) bci_max[i] <- round(max(bf), 4)
    }
    if (!is.null(ect1_v)) ect1_iqr[i] <- .s03_safe_iqr(ect1_v[use_idx])

    for (vc in vm_present) {
      # Auriculate clasping is specifically diagnostic on cauline leaves when present
      t_idx <- if (identical(vc, "auriculate_clasping_score") && length(cau_idx) > 0L) cau_idx else use_idx
      vm_out[[vc]][i] <- .s03_safe_med(vm_vecs[[vc]][t_idx], 4L)
    }
  }

  specimen_df$abs_C1_med <- abs_c1
  specimen_df$abs_B2_med <- abs_b2
  specimen_df$bas_blade_wid_q75 <- bw_q75
  specimen_df$bas_blade_wid_iqr <- bw_iqr
  specimen_df$bas_bci_max <- bci_max
  specimen_df$rosette_ECT1_iqr <- ect1_iqr
  for (vc in vm_present) specimen_df[[vc]] <- vm_out[[vc]]
  for (sc in so_present) specimen_df[[sc]] <- so_out[[sc]]
  specimen_df
}
