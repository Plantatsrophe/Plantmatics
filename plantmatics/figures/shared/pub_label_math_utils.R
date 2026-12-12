if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/figures/shared/pub_label_math_utils.R
# Exact SI-unit botanical trait humanizer, P-value inequality formatter,
# mixed-rank ICN plotmath parser, no-orphan line wrapper, and shared ordination
# symbol/Type legend strip. Pure POSIX ERE; 300-DPI PNG-only.
# ==============================================================================

PLANTMATICS_DISPLAY_NOTHOSPECIES_EPITHETS <- c("memmingeri")

promote_display_nothospecies_r <- function(label_vec) {
  xv <- as.character(label_vec)
  if (length(xv) == 0L) return(character(0))
  vapply(xv, function(s) {
    if (is.na(s) || !nzchar(trimws(s))) return(s)
    s_tr <- trimws(s)
    for (ep in PLANTMATICS_DISPLAY_NOTHOSPECIES_EPITHETS) {
      pat_full <- paste0("^(Packera|P\\.)[[:space:]]+", ep, "($|[^a-z-])")
      if (grepl(pat_full, s_tr) && !grepl("\u00d7", s_tr, fixed = TRUE)) {
        s_tr <- sub(paste0("^(Packera|P\\.)[[:space:]]+(", ep, ")"), "\\1 \u00d7\\2", s_tr)
      }
    }
    s_tr
  }, character(1), USE.NAMES = FALSE)
}

format_pub_pvalue_r <- function(p_val, prefix = "P", digits = 2L) {
  pv <- suppressWarnings(as.numeric(p_val))
  if (length(pv) == 0L) return(character(0))
  vapply(pv, function(p) {
    if (!is.finite(p) || p < 0) return(paste0(prefix, " = NA"))
    if (p < 0.0001) return(paste0(prefix, " < 0.0001"))
    if (p < 0.01) return(sprintf("%s = %.4f", prefix, p))
    sprintf("%s = %.*g", prefix, as.integer(digits), p)
  }, character(1), USE.NAMES = FALSE)
}

PLANTMATICS_SI_TRAIT_EXTRA_DICT <- c(
  "involucre_height_mm" = "Involucre Height (mm)",
  "involucre_width_mm" = "Involucre Width (mm)",
  "plant_height_cm" = "Plant Height (cm)",
  "log_centsize" = "Log Centroid Size",
  "log_centsize_mm" = "Log Centroid Size (mm)",
  "log_area_mm2" = "Log Lamina Area (mm\u00b2)",
  "log_leaf_area_mm2" = "Log Lamina Area (mm\u00b2)",
  "blade_length_mm" = "Lamina Length (mm)",
  "blade_width_mm" = "Lamina Width (mm)",
  "petiole_length_mm" = "Petiole Length (mm)",
  "petiole_width_mm" = "Petiole Width (mm)",
  "tooth_freq_per_cm" = "Margin Tooth Density (teeth/cm)",
  "sinus_depth_ratio" = "Sinus Indentation Depth Ratio",
  "lateral_lobe_count" = "Lateral Lobe Pairs",
  "auricle_clasping_index" = "Auriculate Stem-Clasping Score",
  "phyllary_melanism_score" = "Phyllary Tip Melanism Index",
  "corymb_interhead_mm" = "Corymb Inter-Capitulum Spacing (mm)",
  "corymb_compactness" = "Corymb Compactness Ratio",
  "root_spread_mm" = "Rhizome & Stolon Crown Spread (mm)",
  "vest_floccose_wool_frac" = "Floccose Wool Coverage Fraction",
  "vest_tomentum_contrast" = "Lamina Tomentum Contrast (CIE L*)",
  "vest_glabrate_index" = "Glabrate Surface Index",
  "s_dev" = "Developmental Shoot Position (s_dev)"
)

humanize_trait_or_axis_label_r <- function(var_names, base_dict = NULL) {
  vapply(as.character(var_names), function(nm) {
    if (is.na(nm) || !nzchar(trimws(nm))) return("")
    base_nm <- sub("_(std|scaled|resid|raw)$", "", trimws(nm))
    if (!is.null(base_dict) && base_nm %in% names(base_dict)) {
      lbl0 <- unname(base_dict[[base_nm]])
      return(gsub("log mm\\^2", "log mm\u00b2", gsub("\\(deg\\)", "(\u00b0)", lbl0)))
    }
    if (base_nm %in% names(PLANTMATICS_SI_TRAIT_EXTRA_DICT)) return(unname(PLANTMATICS_SI_TRAIT_EXTRA_DICT[[base_nm]]))
    if (grepl("^ECT_PC[0-9]+$", base_nm)) return(sub("^ECT_PC([0-9]+)$", "Topological ECT PC\\1", base_nm))
    if (grepl("^Cauline_ECT_PC[0-9]+$", base_nm, ignore.case = TRUE)) return(sub("^Cauline_ECT_PC([0-9]+)$", "Cauline ECT PC\\1", base_nm, ignore.case = TRUE))
    if (grepl("^Basal_ECT_PC[0-9]+$", base_nm, ignore.case = TRUE)) return(sub("^Basal_ECT_PC([0-9]+)$", "Basal ECT PC\\1", base_nm, ignore.case = TRUE))
    if (grepl("^PC[0-9]+$", base_nm)) return(sub("^PC([0-9]+)$", "EFA Morphometric PC\\1", base_nm))
    if (grepl("^vest_", base_nm)) base_nm <- paste0("vestiture_", sub("^vest_", "", base_nm))

    unit_sfx <- ""
    if (grepl("_per_cm$", base_nm)) { unit_sfx <- " (/cm)"; base_nm <- sub("_per_cm$", "", base_nm) }
    else if (grepl("_per_mm$", base_nm)) { unit_sfx <- " (/mm)"; base_nm <- sub("_per_mm$", "", base_nm) }
    else if (grepl("_mm2$", base_nm)) { unit_sfx <- " (mm\u00b2)"; base_nm <- sub("_mm2$", "", base_nm) }
    else if (grepl("_cm2$", base_nm)) { unit_sfx <- " (cm\u00b2)"; base_nm <- sub("_cm2$", "", base_nm) }
    else if (grepl("_mm$", base_nm)) { unit_sfx <- " (mm)"; base_nm <- sub("_mm$", "", base_nm) }
    else if (grepl("_cm$", base_nm)) { unit_sfx <- " (cm)"; base_nm <- sub("_cm$", "", base_nm) }
    else if (grepl("_km$", base_nm)) { unit_sfx <- " (km)"; base_nm <- sub("_km$", "", base_nm) }
    else if (grepl("_m$", base_nm)) { unit_sfx <- " (m)"; base_nm <- sub("_m$", "", base_nm) }
    else if (grepl("_deg$", base_nm)) { unit_sfx <- " (\u00b0)"; base_nm <- sub("_deg$", "", base_nm) }
    else if (grepl("_pct$", base_nm)) { unit_sfx <- " (%)"; base_nm <- sub("_pct$", "", base_nm) }

    clean_t <- tools::toTitleCase(gsub("_", " ", base_nm))
    clean_t <- gsub("(^|[[:space:]])Log1p([[:space:]]|$)", "\\1Log(1+x)\\2", clean_t)
    clean_t <- gsub("(^|[[:space:]])Cie([[:space:]]|$)", "\\1CIE\\2", clean_t)
    clean_t <- gsub("(^|[[:space:]])Ect([[:space:]]|$)", "\\1ECT\\2", clean_t)
    clean_t <- gsub("(^|[[:space:]])Efa([[:space:]]|$)", "\\1EFA\\2", clean_t)
    clean_t <- gsub("(^|[[:space:]])Iqr([[:space:]]|$)", "\\1IQR\\2", clean_t)
    paste0(clean_t, unit_sfx)
  }, character(1), USE.NAMES = FALSE)
}

wrap_no_orphan_units_r <- function(txt_vec, width = 34L) {
  xv <- as.character(txt_vec)
  if (length(xv) == 0L) return(character(0))
  u <- unique(xv)
  ur <- vapply(u, function(s) {
    if (is.na(s) || !nzchar(trimws(s))) return("")
    s_clean <- gsub("deg C", "\u00b0C", gsub("H2O", "H\u2082O", gsub("g/cm3", "g/cm\u00b3", trimws(s), fixed = TRUE), fixed = TRUE), fixed = TRUE)
    # Protect spaces inside short parenthetical units from strwrap line splitting
    m_par <- regexpr("\\([^()]{1,18}\\)$", s_clean)
    if (m_par > 0L) {
      pre <- substr(s_clean, 1L, m_par - 1L)
      par_tok <- gsub(" ", "\u00a0", substr(s_clean, m_par, nchar(s_clean)), fixed = TRUE)
      s_clean <- paste0(pre, par_tok)
    }
    wrapped <- paste(strwrap(s_clean, width = as.integer(width)), collapse = "\n")
    gsub("\u00a0", " ", wrapped, fixed = TRUE)
  }, character(1), USE.NAMES = FALSE)
  ur[match(xv, u)]
}

format_icn_repel_plotmath_vec <- function(lbl_vec, bold_all = FALSE, bold_latin = NULL) {
  if (!is.null(bold_latin)) bold_all <- isTRUE(bold_latin)
  xv <- promote_display_nothospecies_r(as.character(lbl_vec))
  if (length(xv) == 0L) return(character(0))
  vapply(xv, function(s) {
    if (is.na(s) || !nzchar(trimws(s))) return('""')
    s_tr <- trimws(s)
    # Detect optional trailing count or tag such as " (n=12)" or " [Harvard_001]"
    suf_txt <- ""
    m_suf <- regexpr("[[:space:]]+(\\([^()]+\\)|\\[[^][]+\\])$", s_tr)
    if (m_suf > 1L) {
      suf_txt <- substr(s_tr, m_suf, nchar(s_tr))
      s_tr <- trimws(substr(s_tr, 1L, m_suf - 1L))
    }
    toks_s <- strsplit(s_tr, "[[:space:]]+")[[1L]]
    tk2 <- if (length(toks_s) >= 2L) toks_s[2L] else ""
    tk2_low <- tolower(tk2)
    is_latin_2nd <- (length(toks_s) >= 2L) && (
      (grepl("^[a-z][a-z-]+$", tk2) && !(tk2_low %in% c("and", "of", "the", "in", "or", "to", "vs", "vs."))) ||
      (tk2_low %in% c("x", "\u00d7", "subsp.", "subsp", "ssp.", "ssp", "var.", "var", "f.", "forma", "sect.", "sect", "ser.", "ser", "subgen.", "subgen", "aff.", "aff", "cf.", "cf", "sp.", "sp")) ||
      grepl("^\u00d7[a-z]", tk2)
    )
    is_nonlatin <- !is_latin_2nd || grepl("^(Morphotype|Ecotype|Complex|Cluster|Deme|Unknown|Unassigned|Novel|Entity|Other|Outgroup|Sector|Lineage|Ancestral)", s_tr, ignore.case = TRUE) ||
      !grepl("^[A-Z][a-z]*\\.?$", toks_s[1L])
    esc_fn <- if (exists(".esc_plotmath_str", mode = "function")) .esc_plotmath_str else function(z) gsub('"', '\\"', z, fixed = TRUE)
    if (is_nonlatin || !exists(".icn_taxon_plotmath_str", mode = "function")) {
      plain_s <- paste0(gsub("_", " ", s_tr), suf_txt)
      return(if (isTRUE(bold_all)) sprintf('bold("%s")', esc_fn(plain_s)) else sprintf('"%s"', esc_fn(plain_s)))
    }
    pm_core <- .icn_taxon_plotmath_str(s_tr, bold_all = bold_all)
    if (nzchar(suf_txt)) {
      suf_pm <- if (isTRUE(bold_all)) sprintf('bold("%s")', esc_fn(trimws(suf_txt))) else sprintf('"%s"', esc_fn(trimws(suf_txt)))
      pm_core <- paste0(pm_core, " ~ ", suf_pm)
    }
    ok_parse <- tryCatch({ parse(text = pm_core); TRUE }, error = function(e) FALSE)
    if (isTRUE(ok_parse)) pm_core else sprintf('"%s"', esc_fn(paste0(s_tr, suf_txt)))
  }, character(1), USE.NAMES = FALSE)
}

extract_type_obstacles_df <- function(df, x_col, y_col, show_uncertain_coord = FALSE) {
  empty_obs <- data.frame(ox = numeric(0), oy = numeric(0))
  if (is.null(df) || !is.data.frame(df) || nrow(df) == 0L || !all(c(x_col, y_col) %in% names(df))) return(empty_obs)
  if (!exists("classify_type_plot_tier_r", mode = "function")) return(empty_obs)
  tiers <- classify_type_plot_tier_r(df)
  keep <- tiers != "None" & (isTRUE(show_uncertain_coord) | tiers != "Passive_Type_Uncertain_Coord")
  xv <- suppressWarnings(as.numeric(df[[x_col]])); yv <- suppressWarnings(as.numeric(df[[y_col]]))
  ok <- keep & is.finite(xv) & is.finite(yv)
  if (!any(ok)) return(empty_obs)
  data.frame(ox = xv[ok], oy = yv[ok])
}

.is_locus_classicus_topotype_r <- function(df) {
  n <- if (is.data.frame(df)) nrow(df) else 0L; if (n == 0L) return(logical(0))
  tb <- function(cl) { if (!(cl %in% names(df))) return(rep(FALSE, n)); v <- df[[cl]]; if (is.logical(v)) !is.na(v) & v else if (is.numeric(v)) is.finite(v) & v != 0 else tolower(trimws(as.character(v))) %in% c("true", "t", "1", "1.0", "yes") }
  tc <- function(cl) { if (!(cl %in% names(df))) return(rep("", n)); v <- tolower(trimws(as.character(df[[cl]]))); v[is.na(v)] <- ""; v }
  sp_c <- intersect(c("species_standardized", "taxon", "scientificName"), names(df))[1L]
  lat_c <- intersect(c("decimalLatitude", "latitude", "lat"), names(df))[1L]; lon_c <- intersect(c("decimalLongitude", "longitude", "lon"), names(df))[1L]
  lat_v <- if (!is.na(lat_c)) suppressWarnings(as.numeric(df[[lat_c]])) else rep(NA_real_, n); lon_v <- if (!is.na(lon_c)) suppressWarnings(as.numeric(df[[lon_c]])) else rep(NA_real_, n)
  has_xy <- is.finite(lat_v) & is.finite(lon_v); has_geo <- if (!is.na(lat_c) && !is.na(lon_c)) has_xy else rep(TRUE, n)
  is_tp <- tb("is_type_specimen") | (if (exists("classify_type_plot_tier_r", mode = "function")) classify_type_plot_tier_r(df) != "None" else rep(FALSE, n))
  base_ok <- !is_tp & !tb("is_centroid_or_inst_coord") & has_geo
  tier_ok <- tc("determiner_tier") %in% c("tier_1_gold", "tier_1b_author_hypothesis", "tier_2_silver")
  sp_raw <- if (!is.na(sp_c)) trimws(as.character(df[[sp_c]])) else rep("", n); sp_low <- tolower(sp_raw)
  out <- base_ok & tb("is_locus_classicus_topotype")
  if (exists(".resolve_locus_classicus_topotype_rows", mode = "function")) {
    for (sp_u in unique(sp_raw[base_ok & tier_ok & nzchar(sp_raw)])) {
      cands <- which(base_ok & tier_ok & sp_raw == sp_u)
      if (length(cands) > 0L) { hit <- tryCatch(.resolve_locus_classicus_topotype_rows(df, cands, sp_u, strict_only = TRUE), error = function(e) integer(0)); if (length(hit) > 0L) out[hit] <- TRUE }
    }
    return(out)
  }
  loc <- tc("locality"); cnty <- tc("county"); st <- tc("stateProvince"); hab <- tc("habitat")
  is_nc <- grepl("north[[:space:]]+carolina|^nc$", st); is_sc <- !nzchar(st) | grepl("south[[:space:]]+carolina|^sc$", st); is_pick <- grepl("pickens", ifelse(nzchar(cnty), cnty, loc))
  d_km <- rep(Inf, n); if (any(has_xy)) { r <- pi / 180.0; a <- sin((lat_v[has_xy] - 34.4770) * r / 2.0)^2 + cos(34.4770 * r) * cos(lat_v[has_xy] * r) * sin((lon_v[has_xy] + 80.6580) * r / 2.0)^2; d_km[has_xy] <- 6371.0 * 2.0 * atan2(sqrt(pmax(0.0, a)), sqrt(pmax(0.0, 1.0 - a))) }
  is_kw <- grepl("(forty|40)[[:space:]-]+acres?[[:space:]-]+rock|flat[[:space:]-]+rock|hanging[[:space:]-]+rock", paste(loc, cnty, hab)) & grepl("lancaster|kershaw", ifelse(nzchar(cnty), cnty, loc))
  out | (base_ok & tier_ok & grepl("^packera[[:space:]]+dubia([[:space:]]|$)", sp_low) & is_sc & !is_nc & !is_pick & ((has_xy & d_km <= 28.0) | is_kw))
}
overlay_locus_classicus_topotypes_gg <- function(p, df, x_col, y_col) {
  if (!is.data.frame(df) || nrow(df) == 0L || !all(c(x_col, y_col) %in% names(df))) return(p)
  xv <- suppressWarnings(as.numeric(df[[x_col]])); yv <- suppressWarnings(as.numeric(df[[y_col]]))
  ok <- .is_locus_classicus_topotype_r(df) & is.finite(xv) & is.finite(yv); if (!any(ok)) return(p)
  tdf <- data.frame(tx = xv[ok], ty = yv[ok])
  p + ggplot2::geom_point(data = tdf, ggplot2::aes(x = .data$tx, y = .data$ty), shape = 15L, size = 4.6, color = "white", alpha = 0.88, inherit.aes = FALSE, show.legend = FALSE) +
    ggplot2::geom_point(data = tdf, ggplot2::aes(x = .data$tx, y = .data$ty), shape = 7L, size = 3.8, stroke = 1.15, color = "#0F766E", inherit.aes = FALSE, show.legend = FALSE)
}
build_ordination_symbol_key_gg <- function(df = NULL, is_high_n = TRUE, show_uncertain_coord = FALSE, contour_pct = 50L, has_contours = NULL, has_density = NULL, ...) {
  if (!exists("extract_shared_legend_gg", mode = "function")) return(NULL)
  tiers <- if (is.data.frame(df) && nrow(df) > 0L && exists("classify_type_plot_tier_r", mode = "function")) classify_type_plot_tier_r(df) else character(0)
  has_conf <- any(tiers == "Confirmed_Type_Control"); has_syn <- any(tiers == "Type_Synonymy_Candidate")
  has_unc <- isTRUE(show_uncertain_coord) && any(tiers == "Passive_Type_Uncertain_Coord")
  has_topo <- any(.is_locus_classicus_topotype_r(df))
  items <- character(0); cols <- character(0); shps <- integer(0); ltys <- character(0); lws <- numeric(0)
  add_k <- function(lbl, col, shp, lty, lw) { items <<- c(items, lbl); cols <<- c(cols, col); shps <<- c(shps, as.integer(shp)); ltys <<- c(ltys, lty); lws <<- c(lws, lw) }
  show_c <- if (is.null(has_contours)) isTRUE(is_high_n) else isTRUE(has_contours)
  show_d <- if (is.null(has_density)) isTRUE(is_high_n) else isTRUE(has_density)
  if (show_c) add_k(sprintf("%d%% Core Contour", as.integer(contour_pct)), "#1E293B", NA_integer_, "solid", 0.95)
  if (show_d) add_k("2D Kernel Density", "#94A3B8", NA_integer_, "dotted", 0.75)
  if (show_c || show_d) add_k("Group Medoid", "#0072B2", 1L, "blank", 0.0)
  if (has_conf) add_k("Confirmed Type Control", "#332288", 23L, "blank", 0.0)
  if (has_syn) add_k("Type Synonymy Candidate", "#882255", 24L, "blank", 0.0)
  if (has_unc) add_k("Uncertain-Coord Type", "#64748B", 1L, "blank", 0.0)
  if (has_topo) add_k("Locus Classicus Topotype", "#0F766E", 7L, "blank", 0.0)
  if (length(items) == 0L) return(NULL)
  dk <- data.frame(x = rep(c(1.0, 2.0), each = length(items)), y = 1.0, item = factor(rep(items, times = 2L), levels = items), stringsAsFactors = FALSE)
  names(cols) <- items; names(shps) <- items; names(ltys) <- items
  p0 <- ggplot2::ggplot(dk, ggplot2::aes(x = .data$x, y = .data$y, color = .data$item, shape = .data$item, linetype = .data$item)) +
    ggplot2::geom_line(linewidth = 0.9) + ggplot2::geom_point(size = 3.1, stroke = 1.05, fill = NA) +
    ggplot2::scale_color_manual(values = cols, name = "Symbol Key:") + ggplot2::scale_shape_manual(values = shps, name = "Symbol Key:") +
    ggplot2::scale_linetype_manual(values = ltys, name = "Symbol Key:") +
    ggplot2::guides(color = ggplot2::guide_legend(nrow = 1L, byrow = TRUE, override.aes = list(linewidth = lws, shape = shps, size = 3.1, stroke = 1.05, fill = NA))) +
    theme_plantmatics_pub(base_size = 11.0) +
    ggplot2::theme(legend.position = "bottom", legend.title = ggplot2::element_text(face = "bold", size = 10.0, margin = ggplot2::margin(r = 12)),
      legend.text = ggplot2::element_text(size = 9.8, margin = ggplot2::margin(r = 10)), legend.key.spacing.x = grid::unit(8, "pt"), legend.margin = ggplot2::margin(2, 8, 2, 8))
  extract_shared_legend_gg(p0, position = "bottom")
}
