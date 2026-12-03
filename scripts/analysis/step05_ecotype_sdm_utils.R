#!/usr/bin/env Rscript
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: scripts/analysis/step05_ecotype_sdm_utils.R
# Project: Plantmatics / Packera Species Delimitation Pipeline (NCU)
# Description:
#   Below-species intraspecific per-ecotype SDM helpers (Smith et al. 2019;
#   Chardon et al. 2020) and ENMeval 2.0-style marginal response curve
#   extraction across validated Step 05 ecological regimes.
# ==============================================================================

build_per_ecotype_response_curves <- function(all_sdm_artifacts, focal_artifacts, rv, rlbl) {
  if (is.null(all_sdm_artifacts) || length(all_sdm_artifacts) == 0L || length(rv) == 0L) return(NULL)
  eco_keys <- names(all_sdm_artifacts)[grepl("^Ecotype_", names(all_sdm_artifacts))]
  use_keys <- if (length(eco_keys) >= 2L) eco_keys else if (!is.null(focal_artifacts)) focal_artifacts$taxon else names(all_sdm_artifacts)[1L]
  ug <- seq(0.0, 1.0, length.out = 100L)
  out_rows <- list()
  for (tk in use_keys) {
    art <- if (tk %in% names(all_sdm_artifacts)) all_sdm_artifacts[[tk]] else focal_artifacts
    if (is.null(art) || is.null(art$X_comb) || is.null(art$mx_full)) next
    rv_k <- intersect(rv, colnames(art$X_comb))
    if (length(rv_k) == 0L) next
    pm <- art$X_comb[art$p_vec == 1L, , drop = FALSE]; if (nrow(pm) == 0L) pm <- art$X_comb
    mrow <- as.data.frame(as.list(apply(pm, 2L, stats::median, na.rm = TRUE)), check.names = FALSE)
    for (vi in seq_along(rv_k)) {
      vn <- rv_k[vi]
      lbl_v <- rlbl[match(vn, rv)]
      vr <- as.numeric(art$X_comb[[vn]])
      qlo <- as.numeric(stats::quantile(vr, 0.05, na.rm = TRUE))
      qhi <- as.numeric(stats::quantile(vr, 0.95, na.rm = TRUE))
      if (!is.finite(qlo) || !is.finite(qhi) || abs(qhi - qlo) < 1e-8) {
        qlo <- min(vr, na.rm = TRUE); qhi <- max(vr, na.rm = TRUE)
      }
      if (!is.finite(qlo) || !is.finite(qhi)) next
      edf <- mrow[rep(1L, 100L), , drop = FALSE]
      xs <- qlo + ug * (qhi - qlo)
      edf[[vn]] <- xs
      suit_v <- tryCatch(as.numeric(art$mx_full$predict_cloglog(edf)), error = function(e) rep(NA_real_, 100L))
      out_rows[[length(out_rows) + 1L]] <- data.frame(
        predictor = rep(lbl_v, 100L),
        ecotype = rep(gsub("_", " ", as.character(tk)), 100L),
        x_val = xs,
        suitability = suit_v,
        stringsAsFactors = FALSE
      )
    }
  }
  if (length(out_rows) == 0L) NULL else do.call(rbind, out_rows)
}

resolve_sdm_target_groups_with_ecotypes <- function(df_raw, is_intra = FALSE, focal_taxon = "", min_n_ecotype = 8L) {
  if (is.null(df_raw) || nrow(df_raw) == 0L) return(list(groups = character(0), masks = list()))
  masks <- list()
  if (isTRUE(is_intra)) {
    sp_lbl <- if (nzchar(trimws(as.character(focal_taxon)))) trimws(as.character(focal_taxon)) else {
      sv <- stats::na.omit(trimws(as.character(df_raw$species_standardized)))
      if (length(sv) > 0L) sv[1L] else "Focal_Taxon"
    }
    masks[[sp_lbl]] <- rep(TRUE, nrow(df_raw))
    eco_v <- if ("analysis_group" %in% names(df_raw)) trimws(as.character(df_raw$analysis_group)) else if ("ecotype_regime" %in% names(df_raw)) trimws(as.character(df_raw$ecotype_regime)) else character(0)
    if (length(eco_v) == nrow(df_raw)) {
      u_eco <- sort(unique(eco_v[grepl("^Ecotype_", eco_v)]))
      for (ec in u_eco) {
        m_ec <- !is.na(eco_v) & (eco_v == ec)
        if (sum(m_ec) >= as.integer(min_n_ecotype)) masks[[ec]] <- m_ec
      }
    }
    return(list(groups = names(masks), masks = masks))
  }
  sp_v <- trimws(as.character(df_raw$species_standardized))
  u_sp <- sort(unique(sp_v[!is.na(sp_v) & nzchar(sp_v) & sp_v != "Unknown" & tolower(sp_v) != "packera sp. nov."]))
  for (sp in u_sp) {
    m_sp <- !is.na(sp_v) & (sp_v == sp)
    if (sum(m_sp) >= 8L) masks[[sp]] <- m_sp
  }
  list(groups = names(masks), masks = masks)
}
