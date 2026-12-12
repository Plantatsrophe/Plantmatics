#!/usr/bin/env Rscript
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/morphometrics/efa_ect/step03_vestiture_phenophase_utils.R
# Project: Plantmatics Integrative Morphometrics and Phylogenomics Pipeline (NCU)
# Description:
#   Taxon-blind mixed-effects phenophase standardization for foliar vestiture.
#   Fits a closed-form BLAS within-stratum ridge slope against continuous Step 02
#   phenophase covariates (`bud_fraction`, `anthesis_dominance_weight`, and
#   `dominant_pappus_ratio`) and projects every OTU onto standardized peak
#   anthesis (bud = 0, anthesis = 1, pappus = 0), preserving true interspecific
#   tomentum baselines while removing seasonal post-anthesis glabrescence.
# Pure POSIX ERE compliant (zero Perl escapes).
# ==============================================================================

.extract_phenophase_design_s03 <- function(df) {
  n <- nrow(df)
  num_col <- function(nm) {
    if (!(nm %in% names(df))) return(rep(NA_real_, n))
    suppressWarnings(as.numeric(df[[nm]]))
  }
  tot <- num_col("total_capitula")
  nb <- num_col("n_bud"); na_h <- num_col("n_anthesis"); nf <- num_col("n_fruiting")
  bud_f <- num_col("bud_fraction")
  miss_b <- !is.finite(bud_f) & is.finite(nb) & is.finite(tot) & (tot > 0.0)
  bud_f[miss_b] <- pmin(1.0, pmax(0.0, nb[miss_b] / tot[miss_b]))

  anth_w <- num_col("anthesis_dominance_weight")
  miss_a <- !is.finite(anth_w) & is.finite(na_h) & is.finite(tot) & (tot > 0.0)
  anth_w[miss_a] <- pmin(1.0, pmax(0.0, na_h[miss_a] / tot[miss_a]))

  pap_r <- num_col("dominant_pappus_ratio")
  miss_p <- !is.finite(pap_r) & is.finite(nf) & is.finite(tot) & (tot > 0.0)
  pap_r[miss_p] <- pmin(1.0, pmax(0.0, nf[miss_p] / tot[miss_p]))

  has_any <- is.finite(bud_f) | is.finite(anth_w) | is.finite(pap_r)
  bud_f[!is.finite(bud_f)] <- 0.0
  anth_w[!is.finite(anth_w)] <- ifelse(has_any[!is.finite(anth_w)], pmax(0.0, 1.0 - bud_f[!is.finite(anth_w)] - pap_r[!is.finite(anth_w)]), 1.0)
  pap_r[!is.finite(pap_r)] <- 0.0

  # Center relative to standardized peak anthesis target: (bud = 0, anthesis = 1, pappus = 0)
  X <- cbind(bud_delta = bud_f - 0.0, anthesis_delta = anth_w - 1.0, pappus_delta = pap_r - 0.0)
  list(X = X, has_obs = has_any)
}

standardize_vestiture_to_peak_anthesis_r <- function(specimen_df, ridge_lambda = 1.0, min_obs = 12L) {
  if (!is.data.frame(specimen_df) || nrow(specimen_df) == 0L) return(specimen_df)
  n <- nrow(specimen_df)
  ph <- .extract_phenophase_design_s03(specimen_df)
  X <- ph$X; has_ph <- ph$has_obs

  # Taxon-blind spatial/institution random-intercept grouping via 0.5-deg grid or all-cohort fallback
  grp <- rep("G_ALL", n)
  if (all(c("decimalLatitude", "decimalLongitude") %in% names(specimen_df))) {
    la <- suppressWarnings(as.numeric(specimen_df$decimalLatitude))
    lo <- suppressWarnings(as.numeric(specimen_df$decimalLongitude))
    ok_ll <- is.finite(la) & is.finite(lo)
    if (sum(ok_ll) >= min_obs) {
      grp[ok_ll] <- paste0("C_", as.integer(floor(la[ok_ll] * 2.0)), "_", as.integer(floor(lo[ok_ll] * 2.0)))
    }
  }
  # Collapse singleton cells into G_ALL so within-cell centering never absorbs degrees of freedom
  tab_g <- table(grp)
  sing_g <- names(tab_g[tab_g < 3L])
  if (length(sing_g) > 0L) grp[grp %in% sing_g] <- "G_ALL"

  trait_map <- c(
    vest_white_wool_frac = "vest_peak_wool_frac",
    vest_wool_whiteness_idx = "vest_peak_whiteness_idx",
    abaxial_cie_l_sheet_delta = "vest_peak_cie_l_delta"
  )
  for (src_col in names(trait_map)) {
    dst_col <- unname(trait_map[[src_col]])
    if (!(src_col %in% names(specimen_df))) next
    y_raw <- suppressWarnings(as.numeric(specimen_df[[src_col]]))
    y_out <- y_raw
    ok_i <- which(is.finite(y_raw) & has_ph)
    if (length(ok_i) >= min_obs) {
      Xc <- X[ok_i, , drop = FALSE]; yc <- y_raw[ok_i]; gc_v <- grp[ok_i]
      # Within-group centering isolates the shared seasonal phenophase slope without shifting taxon baselines
      for (g_id in unique(gc_v)) {
        ig <- which(gc_v == g_id)
        if (length(ig) >= 2L) {
          Xc[ig, ] <- sweep(Xc[ig, , drop = FALSE], 2L, colMeans(Xc[ig, , drop = FALSE]), "-")
          yc[ig] <- yc[ig] - mean(yc[ig])
        } else {
          Xc[ig, ] <- 0.0; yc[ig] <- 0.0
        }
      }
      var_ok <- apply(Xc, 2L, function(v) sum(v^2) > 1e-6)
      if (any(var_ok)) {
        Xm <- Xc[, var_ok, drop = FALSE]
        p_m <- ncol(Xm)
        XtX <- crossprod(Xm) + diag(as.numeric(ridge_lambda), nrow = p_m, ncol = p_m)
        beta <- tryCatch(as.numeric(solve(XtX, crossprod(Xm, yc))), error = function(e) rep(0.0, p_m))
        beta[!is.finite(beta)] <- 0.0
        adj <- as.numeric(X[ok_i, var_ok, drop = FALSE] %*% beta)
        y_adj <- y_raw[ok_i] - adj
        if (identical(src_col, "vest_white_wool_frac")) y_adj <- pmin(1.0, pmax(0.0, y_adj))
        y_out[ok_i] <- round(y_adj, 5)
      }
    }
    specimen_df[[dst_col]] <- y_out
  }
  specimen_df
}
