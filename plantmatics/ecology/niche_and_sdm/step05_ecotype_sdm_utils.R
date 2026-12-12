#!/usr/bin/env Rscript
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/ecology/niche_and_sdm/step05_ecotype_sdm_utils.R
# Project: Plantmatics / Packera Species Delimitation Pipeline (NCU)
# Description:
#   Below-species intraspecific per-ecotype SDM helpers (Smith et al. 2019;
#   Chardon et al. 2020): per-ecotype occurrence eligibility and topotype
#   anchor promotion, ecotype-scoped accessible-M background subsetting, and
#   ENMeval 2.0-style marginal response curve extraction.
# ==============================================================================

.eco_coerce_bool <- function(x, n) {
  if (n <= 0L) return(logical(0))
  if (is.null(x) || length(x) == 0L) return(rep(FALSE, n))
  if (length(x) != n) x <- rep_len(x, n)
  if (is.logical(x)) return(!is.na(x) & x)
  if (is.numeric(x) || is.integer(x)) return(!is.na(x) & is.finite(x) & (x != 0))
  sx <- tolower(trimws(as.character(x))); !is.na(sx) & (sx %in% c("true", "1", "t", "yes"))
}

resolve_per_ecotype_sdm_eligibility <- function(df_raw, grp_vec, elig_mask, elig_coord_only, is_hard_excl, cl_sdm, mcd_sdm, is_elig_type, unc_col) {
  n <- if (!is.null(df_raw)) nrow(df_raw) else 0L
  if (n <= 0L) return(list(grp_vec = character(0), elig_mask = logical(0), sdm_prior_weight_01 = numeric(0)))

  elig_coord_only <- .eco_coerce_bool(elig_coord_only, n); is_hard_excl <- .eco_coerce_bool(is_hard_excl, n)
  cl_sdm <- .eco_coerce_bool(cl_sdm, n); mcd_sdm <- .eco_coerce_bool(mcd_sdm, n)
  is_elig_type <- .eco_coerce_bool(is_elig_type, n)
  is_topo <- .eco_coerce_bool(if ("is_locus_classicus_topotype" %in% names(df_raw)) df_raw$is_locus_classicus_topotype else NULL, n)
  if ("topotype_status" %in% names(df_raw)) {
    ts_chr <- as.character(df_raw$topotype_status)
    is_topo <- is_topo | (!is.na(ts_chr) & grepl("topotype", ts_chr, ignore.case = TRUE))
  }
  is_topo <- .eco_coerce_bool(is_topo, n)

  grp_out <- if (is.null(grp_vec) || length(grp_vec) == 0L) rep("Unknown", n) else as.character(rep_len(grp_vec, n))
  grp_out[is.na(grp_out) | !nzchar(grp_out)] <- "Unknown"

  unc_raw <- if (is.null(unc_col) || length(unc_col) == 0L) rep(NA_real_, n) else rep_len(unc_col, n)
  unc_num <- suppressWarnings(as.numeric(if (is.factor(unc_raw)) as.character(unc_raw) else unc_raw))
  u_edaph_2k <- is.na(unc_num) | (is.finite(unc_num) & unc_num > 0.0 & unc_num <= 2000.0)
  u_edaph_1k <- is.na(unc_num) | (is.finite(unc_num) & unc_num > 0.0 & unc_num <= 1000.0)

  w <- if ("sdm_prior_weight_01" %in% names(df_raw)) suppressWarnings(as.numeric(df_raw$sdm_prior_weight_01)) else rep(0.0, n)
  if (length(w) != n) w <- rep_len(w, n); w[!is.finite(w)] <- 0.0

  topo_clean <- is_topo & !is_hard_excl & !(cl_sdm | mcd_sdm) & elig_coord_only
  if (any(topo_clean)) w[topo_clean] <- pmax(w[topo_clean], ifelse(u_edaph_1k[topo_clean], 0.90, ifelse(u_edaph_2k[topo_clean], 0.65, 0.0)))

  grp_out[grepl("^Ecotype_[0-9]+_", grp_out) & !u_edaph_2k] <- "Unknown"
  elig_mask_out <- elig_coord_only & (w > 0.0) & !is_hard_excl

  elig_clean_2k <- elig_coord_only & u_edaph_2k & !is_hard_excl & (!(cl_sdm | mcd_sdm) | is_elig_type | is_topo)
  eco_grps <- unique(grp_out[grepl("^Ecotype_[0-9]+_", grp_out)])
  for (eg in eco_grps) {
    in_eg <- grp_out == eg
    if (sum(in_eg & elig_clean_2k) >= 8L && sum(in_eg & elig_mask_out) < 5L) {
      p1 <- in_eg & elig_clean_2k & u_edaph_1k; p2 <- in_eg & elig_clean_2k & !u_edaph_1k
      if (any(p1)) w[p1] <- pmax(w[p1], 0.55)
      if (any(p2)) w[p2] <- pmax(w[p2], 0.40)
    }
  }
  elig_mask_out <- elig_coord_only & (w > 0.0) & !is_hard_excl
  list(grp_vec = grp_out, elig_mask = elig_mask_out, sdm_prior_weight_01 = w)
}

subset_ecotype_accessible_bg <- function(bg_pool_df, pres_df, epa_m = NULL, is_ecotype = FALSE, min_bg = 500L, buffer_m = 200000.0) {
  min_bg_n <- max(1L, as.integer(min_bg))
  if (!isTRUE(is_ecotype) || is.null(bg_pool_df) || nrow(bg_pool_df) < min_bg_n ||
      is.null(pres_df) || nrow(pres_df) < 5L || !requireNamespace("sf", quietly = TRUE)) return(bg_pool_df)
  resolve_xy <- function(d) if (all(c("longitude", "latitude") %in% names(d))) c("longitude", "latitude") else if (all(c("lon", "lat") %in% names(d))) c("lon", "lat") else NULL
  p_cols <- resolve_xy(pres_df); b_cols <- resolve_xy(bg_pool_df)
  if (is.null(p_cols) || is.null(b_cols)) return(bg_pool_df)

  px <- suppressWarnings(as.numeric(pres_df[[p_cols[1L]]])); py <- suppressWarnings(as.numeric(pres_df[[p_cols[2L]]]))
  p_ok <- is.finite(px) & is.finite(py); if (sum(p_ok) < 5L) return(bg_pool_df)
  bx <- suppressWarnings(as.numeric(bg_pool_df[[b_cols[1L]]])); by <- suppressWarnings(as.numeric(bg_pool_df[[b_cols[2L]]]))
  b_ok <- is.finite(bx) & is.finite(by); if (sum(b_ok) < min_bg_n) return(bg_pool_df)

  old_s2 <- suppressMessages(sf::sf_use_s2(FALSE)); on.exit(suppressMessages(sf::sf_use_s2(old_s2)), add = TRUE)
  keep <- tryCatch({
    pres_sf <- sf::st_transform(sf::st_as_sf(data.frame(x = px[p_ok], y = py[p_ok]), coords = c("x", "y"), crs = 4326L), 5070L)
    dom_m <- sf::st_buffer(sf::st_convex_hull(sf::st_union(pres_sf)), dist = as.numeric(buffer_m))
    if (!is.null(epa_m) && inherits(epa_m, "sf") && nrow(epa_m) > 0L) {
      dom_m <- tryCatch({
        crs_e <- sf::st_crs(epa_m)
        epa_5070 <- if (!is.na(crs_e) && (identical(as.integer(crs_e$epsg), 5070L) || isTRUE(crs_e == sf::st_crs(5070L)))) {
          epa_m
        } else if (is.na(crs_e)) {
          sf::st_transform(sf::st_set_crs(epa_m, 4326L), 5070L)
        } else sf::st_transform(epa_m, 5070L)
        occ_idx <- which(lengths(suppressMessages(sf::st_intersects(epa_5070, pres_sf))) > 0L)
        if (length(occ_idx) > 0L) {
          epa_occ <- sf::st_geometry(epa_5070[occ_idx, , drop = FALSE])
          if (any(!sf::st_is_valid(epa_occ))) epa_occ <- sf::st_make_valid(epa_occ)
          suppressMessages(sf::st_union(dom_m, sf::st_union(epa_occ)))
        } else dom_m
      }, error = function(e) dom_m)
    }
    bg_sf <- sf::st_transform(sf::st_as_sf(data.frame(x = bx[b_ok], y = by[b_ok]), coords = c("x", "y"), crs = 4326L), 5070L)
    out_k <- rep(FALSE, nrow(bg_pool_df)); out_k[b_ok] <- lengths(suppressMessages(sf::st_intersects(bg_sf, dom_m))) > 0L
    out_k
  }, error = function(e) NULL)

  if (!is.null(keep) && length(keep) == nrow(bg_pool_df) && sum(keep, na.rm = TRUE) >= min_bg_n) bg_pool_df[keep, , drop = FALSE] else bg_pool_df
}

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
