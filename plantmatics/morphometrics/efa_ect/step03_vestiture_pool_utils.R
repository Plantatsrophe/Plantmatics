# ==============================================================================
# Module: plantmatics/morphometrics/efa_ect/step03_vestiture_pool_utils.R
# Step 03 Tier 1 + Tier 2 All-Leaf & Partial-Leaf Vestiture Pooling:
#   Pools calibrated Model D lamina vestiture scores across:
#     - Tier 0: EFA/ECT QC-passing whole leaves (`extracted_leaves`)
#     - Tier 1: Outline-flagged non-archival leaves (`extracted_leaves`, efa_qc_pass = 0)
#     - Tier 2: Unsegmented `Leaf_PARTIAL` detections (`leaf_partial_vestiture`)
#   Uses zone-stratified (basal-preferred) surface-balanced medians
#   (`0.5 * (med_adaxial + med_abaxial)` when both surfaces are observed) so
#   outline/shape traits remain 100% locked to intact leaves while foliar wool
#   harvests every usable lamina surface on the sheet.
# Pure POSIX ERE compliant.
# ==============================================================================

.s03_surface_balanced_med <- function(vals, is_abax) {
  ok <- is.finite(vals)
  if (!any(ok)) return(NA_real_)
  v <- vals[ok]
  ab <- is_abax[ok]
  v_ad <- v[!ab]
  v_ab <- v[ab]
  if (length(v_ad) >= 1L && length(v_ab) >= 1L) {
    return(round(0.5 * (stats::median(v_ad) + stats::median(v_ab)), 4L))
  }
  round(stats::median(v), 4L)
}

enrich_step03_vestiture_from_all_leaves_r <- function(specimen_df) {
  if (is.null(specimen_df) || !is.data.frame(specimen_df) || nrow(specimen_df) == 0L) {
    return(specimen_df)
  }
  if (!("catalogNumber" %in% names(specimen_df))) return(specimen_df)
  if (!exists("connect_packera_db", mode = "function") || !exists("db_table_exists_safe", mode = "function")) {
    return(specimen_df)
  }
  conn <- tryCatch(connect_packera_db(read_only = TRUE), error = function(e) NULL)
  if (is.null(conn)) return(specimen_df)
  on.exit(disconnect_packera_db(conn), add = TRUE)

  if (!db_table_exists_safe(conn, "extracted_leaves")) return(specimen_df)
  el_cols <- tryCatch(DBI::dbListFields(conn, "extracted_leaves"), error = function(e) character(0))
  if (!("vest_wool_whiteness_idx" %in% el_cols)) return(specimen_df)

  cats_u <- unique(trimws(as.character(specimen_df$catalogNumber)))
  cats_u <- cats_u[!is.na(cats_u) & nzchar(cats_u)]
  if (length(cats_u) == 0L) return(specimen_df)

  has_ab_col <- "is_abaxial_pressed_leaf" %in% el_cols
  has_abd_col <- "abaxial_cie_l_sheet_delta" %in% el_cols
  has_wf_col <- "vest_white_wool_frac" %in% el_cols
  has_qfr_col <- "qc_flag_reason" %in% el_cols
  has_lz_col <- "leaf_zone" %in% el_cols

  cat_pred <- if (length(cats_u) <= 500L) {
    q_c <- paste(vapply(cats_u, function(x) as.character(DBI::dbQuoteString(conn, x)), character(1L)), collapse = ", ")
    sprintf(" AND catalogNumber IN (%s)", q_c)
  } else {
    ""
  }

  q_el <- paste0(
    "SELECT catalogNumber, COALESCE(plant_individual_id, 0) AS plant_individual_id, ",
    if (has_lz_col) "LOWER(COALESCE(leaf_zone, 'basal')) AS leaf_zone, " else "'basal' AS leaf_zone, ",
    "vest_wool_whiteness_idx, ",
    if (has_wf_col) "vest_white_wool_frac, " else "NULL AS vest_white_wool_frac, ",
    if (has_ab_col) "COALESCE(is_abaxial_pressed_leaf, 0) AS is_abaxial_pressed_leaf, " else "0 AS is_abaxial_pressed_leaf, ",
    if (has_abd_col) "abaxial_cie_l_sheet_delta " else "NULL AS abaxial_cie_l_sheet_delta ",
    "FROM extracted_leaves WHERE vest_wool_whiteness_idx IS NOT NULL",
    if (has_qfr_col) " AND COALESCE(qc_flag_reason, '') NOT LIKE '%NON_PLANT_ARCHIVAL_ARTIFACT%'" else "",
    cat_pred
  )

  has_pv <- db_table_exists_safe(conn, "leaf_partial_vestiture")
  sql <- if (has_pv) {
    paste0(
      q_el,
      " UNION ALL ",
      "SELECT catalogNumber, COALESCE(plant_individual_id, 0) AS plant_individual_id, ",
      "LOWER(COALESCE(leaf_zone, 'basal')) AS leaf_zone, ",
      "vest_wool_whiteness_idx, vest_white_wool_frac, ",
      "COALESCE(is_abaxial_pressed_leaf, 0) AS is_abaxial_pressed_leaf, ",
      "abaxial_cie_l_sheet_delta ",
      "FROM leaf_partial_vestiture WHERE vest_wool_whiteness_idx IS NOT NULL",
      cat_pred
    )
  } else {
    q_el
  }

  pool_df <- tryCatch(DBI::dbGetQuery(conn, sql), error = function(e) NULL)
  disconnect_packera_db(conn)
  on.exit(NULL, add = FALSE)

  if (is.null(pool_df) || nrow(pool_df) == 0L) return(specimen_df)
  pool_df$catalogNumber <- trimws(as.character(pool_df$catalogNumber))
  if (length(cats_u) > 500L) {
    pool_df <- pool_df[pool_df$catalogNumber %in% cats_u, , drop = FALSE]
    if (nrow(pool_df) == 0L) return(specimen_df)
  }

  p_pid <- suppressWarnings(as.integer(pool_df$plant_individual_id)); p_pid[is.na(p_pid)] <- 0L
  p_keys <- paste(pool_df$catalogNumber, p_pid, sep = "__")
  p_lz <- tolower(trimws(as.character(pool_df$leaf_zone)))
  p_vw <- suppressWarnings(as.numeric(pool_df$vest_wool_whiteness_idx))
  p_wf <- suppressWarnings(as.numeric(pool_df$vest_white_wool_frac))
  p_ab <- !is.na(pool_df$is_abaxial_pressed_leaf) & (suppressWarnings(as.integer(pool_df$is_abaxial_pressed_leaf)) == 1L)
  p_abd <- suppressWarnings(as.numeric(pool_df$abaxial_cie_l_sheet_delta))
  p_abd[!is.finite(p_abd) & p_ab & is.finite(p_vw)] <- p_vw[!is.finite(p_abd) & p_ab & is.finite(p_vw)]

  grp_pid <- split(seq_len(nrow(pool_df)), p_keys)
  grp_cat <- split(seq_len(nrow(pool_df)), pool_df$catalogNumber)

  s_cat <- trimws(as.character(specimen_df$catalogNumber))
  s_pid <- if ("plant_individual_id" %in% names(specimen_df)) {
    v <- suppressWarnings(as.integer(specimen_df$plant_individual_id)); v[is.na(v)] <- 0L; v
  } else rep(0L, nrow(specimen_df))
  s_keys <- paste(s_cat, s_pid, sep = "__")

  n_s <- nrow(specimen_df)
  vw_out <- if ("vest_wool_whiteness_idx" %in% names(specimen_df)) suppressWarnings(as.numeric(specimen_df$vest_wool_whiteness_idx)) else rep(NA_real_, n_s)
  wf_out <- if ("vest_white_wool_frac" %in% names(specimen_df)) suppressWarnings(as.numeric(specimen_df$vest_white_wool_frac)) else rep(NA_real_, n_s)
  abd_out <- if ("abaxial_cie_l_sheet_delta" %in% names(specimen_df)) suppressWarnings(as.numeric(specimen_df$abaxial_cie_l_sheet_delta)) else rep(NA_real_, n_s)

  n_enriched <- 0L
  for (i in seq_len(n_s)) {
    idx <- grp_pid[[s_keys[i]]]
    if (length(idx) == 0L) idx <- grp_cat[[s_cat[i]]]
    if (length(idx) == 0L) next
    bas_i <- idx[is.na(p_lz[idx]) | p_lz[idx] == "basal"]
    use_i <- if (length(bas_i) >= 2L) bas_i else idx
    vw_val <- .s03_surface_balanced_med(p_vw[use_i], p_ab[use_i])
    wf_val <- .s03_surface_balanced_med(p_wf[use_i], p_ab[use_i])
    ab_vals <- p_abd[use_i]; ab_vals <- ab_vals[is.finite(ab_vals)]
    if (length(ab_vals) == 0L && length(idx) > length(use_i)) {
      ab_vals <- p_abd[idx]; ab_vals <- ab_vals[is.finite(ab_vals)]
    }
    if (is.finite(vw_val)) { vw_out[i] <- vw_val; n_enriched <- n_enriched + 1L }
    if (is.finite(wf_val)) wf_out[i] <- wf_val
    if (length(ab_vals) >= 1L) abd_out[i] <- round(stats::median(ab_vals), 4L)
  }

  if (n_enriched > 0L) {
    specimen_df$vest_wool_whiteness_idx <- vw_out
    specimen_df$vest_white_wool_frac <- wf_out
    specimen_df$abaxial_cie_l_sheet_delta <- abd_out
    message(sprintf("[Step 03 Vestiture Pool] Enriched %d / %d OTUs from %d all-leaf + partial-leaf Model D lamina scores.", n_enriched, n_s, nrow(pool_df)))
  }
  specimen_df
}
