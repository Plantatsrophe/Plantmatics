#!/usr/bin/env Rscript
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/ecology/edaphic/step05_habitat_text_utils.R
# Project: Plantmatics / Packera Species Delimitation Pipeline (NCU)
# Description:
#   Zero-leakage herbarium locality substrate parser (pure POSIX ERE) and
#   independent ecotype corroboration summary covering georeferenced and
#   ungeoreferenced vouchers. Output columns NEVER enter spatial predictors.
# ==============================================================================

HABITAT_TEXT_CLASSES <- c(
  "Granitic_Flatrock",
  "Serpentine_Ultramafic",
  "Calcareous_Glade",
  "Shale_Siliceous_Barren",
  "Coastal_Plain_Sand",
  "Appalachian_Bald_Summit",
  "Prairie_Savanna",
  "Wetland_Seep",
  "Unclassified"
)

parse_herbarium_habitat_text <- function(df) {
  if (is.null(df) || !is.data.frame(df) || nrow(df) == 0L) return(character(0))
  n <- nrow(df)
  grab <- function(col_nm) {
    if (!(col_nm %in% names(df))) return(rep("", n))
    v <- as.character(df[[col_nm]]); v[is.na(v)] <- ""; trimws(v)
  }
  txt <- tolower(trimws(paste(grab("locality"), grab("habitat"), grab("occurrenceRemarks"))))
  out <- rep("Unclassified", n)

  m_serp <- grepl("serpentin|ultramafic|soapstone|peridotit|dunite|soldiers[[:space:]]+delight", txt)
  m_calc <- !m_serp & grepl("limeston|dolomit|dolostone|calcareous|cedar[[:space:]]+glade|alvar|chalk|marl|karst|marble", txt)
  m_shale <- !(m_serp | m_calc) & grepl("shale[[:space:]]+barren|shale[[:space:]]+slope|shale[[:space:]]+cliff|shale[[:space:]]+rock|sandstone|snadstone|sand[[:space:]]+stone|boulder[s]?[[:space:]]+and[[:space:]]+cliff|quartzit|chert|novaculit|talus|slate|rock[[:space:]]+cliff|bluff[[:space:]]+rock", txt)
  m_gran <- !(m_serp | m_calc | m_shale) & grepl("granit|flatrock|flat[[:space:]]+rock|gneiss|monadnock|exfoliat|forty[[:space:]]+acre[[:space:]]+rock|stone[[:space:]]+mtn|stone[[:space:]]+mountain|arabia[[:space:]]+mtn|rock[[:space:]]+outcrop|rocky[[:space:]]+outcrop|rock[[:space:]]+ledge", txt)
  m_wet <- !(m_serp | m_calc | m_shale | m_gran) & grepl("seep|seepage[[:space:]]+meadow|swamp|bog|fen|marsh|floodplain|flood[[:space:]]+plain|bottomland|bottom[[:space:]]+land|wet[[:space:]]+meadow|cypress|tupelo|slough|stream[[:space:]]+bank|creek[[:space:]]+bank|river[[:space:]]+bank|river[[:space:]]+bottom|riparian|alluvial|pocosin|bayhead|wet[[:space:]]+ditch|swale|springhead", txt)
  m_sand <- !(m_serp | m_calc | m_shale | m_gran | m_wet) & grepl("coastal[[:space:]]+plain|sandhill|sand[[:space:]]+hill|pine[[:space:]]+barren|sand[[:space:]]+barren|longleaf|flatwood|pineland|dune|sand[[:space:]]+ridge|sand[[:space:]]+road|sandy[[:space:]]+road|sandy[[:space:]]+soil|loamy[[:space:]]+sand|deep[[:space:]]+sand|sandy", txt)
  m_bald <- !(m_serp | m_calc | m_shale | m_gran | m_wet | m_sand) & grepl("grassy[[:space:]]+bald|heath[[:space:]]+bald|mountain[[:space:]]+bald|high[[:space:]]+elevation[[:space:]]+bald|roan[[:space:]]+mtn|roan[[:space:]]+mountain|craggy[[:space:]]+gardens|subalpine[[:space:]]+meadow|alpine[[:space:]]+meadow|rocky[[:space:]]+summit|mountain[[:space:]]+summit|spruce[[:space:]-]+fir|high[[:space:]-]+elevation[[:space:]]+outcrop", txt)
  txt_prai <- gsub("savannah[[:space:]]*,?[[:space:]]*(ga|georgia|river|national|wildlife|refuge|ogeechee|coastal|port|harbor|area|county|airport|city|basin)", " ", txt)
  m_prai <- !(m_serp | m_calc | m_shale | m_gran | m_wet | m_sand | m_bald) & grepl("prairie|savanna|savannah|glade|barren|bluestem|post[[:space:]]+oak|cross[[:space:]]+timbers|blackland|open[[:space:]]+meadow|dry[[:space:]]+woods", txt_prai)

  out[m_serp] <- "Serpentine_Ultramafic"
  out[m_calc] <- "Calcareous_Glade"
  out[m_gran] <- "Granitic_Flatrock"
  out[m_shale] <- "Shale_Siliceous_Barren"
  out[m_wet] <- "Wetland_Seep"
  out[m_bald] <- "Appalachian_Bald_Summit"
  out[m_prai] <- "Prairie_Savanna"
  out[m_sand] <- "Coastal_Plain_Sand"
  out
}

summarize_habitat_text_corroboration <- function(
  df,
  group_col = "ecotype_regime",
  output_csv = NULL,
  demo = FALSE
) {
  if (is.null(df) || !is.data.frame(df) || nrow(df) == 0L) {
    return(list(summary_df = data.frame(), fisher_p = NA_real_, cramers_v = NA_real_))
  }
  d <- df
  if (!("habitat_text_class" %in% names(d))) d$habitat_text_class <- parse_herbarium_habitat_text(d)
  h_cls <- as.character(d$habitat_text_class)
  h_cls[is.na(h_cls) | !nzchar(trimws(h_cls))] <- "Unclassified"

  lat_v <- if ("decimalLatitude" %in% names(d)) suppressWarnings(as.numeric(d$decimalLatitude)) else if ("latitude" %in% names(d)) suppressWarnings(as.numeric(d$latitude)) else rep(NA_real_, nrow(d))
  lon_v <- if ("decimalLongitude" %in% names(d)) suppressWarnings(as.numeric(d$decimalLongitude)) else if ("longitude" %in% names(d)) suppressWarnings(as.numeric(d$longitude)) else rep(NA_real_, nrow(d))
  has_geo <- is.finite(lat_v) & is.finite(lon_v)

  grp <- if (group_col %in% names(d)) trimws(as.character(d[[group_col]])) else rep("", nrow(d))
  grp[is.na(grp) | !nzchar(grp)] <- ifelse(has_geo[is.na(grp) | !nzchar(grp)], "Georeferenced_Unassigned", "Ungeoreferenced_Vouchers")
  grp[!has_geo] <- "Ungeoreferenced_Vouchers"

  u_grps <- sort(unique(grp))
  rows_out <- lapply(u_grps, function(g) {
    idx <- which(grp == g)
    hg <- h_cls[idx]
    classified <- hg[hg != "Unclassified"]
    n_cls <- length(classified)
    dom_h <- if (n_cls > 0L) names(sort(table(classified), decreasing = TRUE))[1L] else "Unclassified"
    dom_pct <- if (n_cls > 0L) round(100.0 * sum(classified == dom_h) / n_cls, 1) else 0.0
    data.frame(
      Group_Label = g,
      N_Total = length(idx),
      N_Habitat_Classified = n_cls,
      Pct_Classified = round(100.0 * n_cls / max(1L, length(idx)), 1),
      Dominant_Habitat_Text = dom_h,
      Dominant_Text_Pct = dom_pct,
      N_Granitic_Flatrock = sum(hg == "Granitic_Flatrock"),
      N_Coastal_Plain_Sand = sum(hg == "Coastal_Plain_Sand"),
      N_Prairie_Savanna = sum(hg == "Prairie_Savanna"),
      N_Calcareous_Glade = sum(hg == "Calcareous_Glade"),
      N_Serpentine_Ultramafic = sum(hg == "Serpentine_Ultramafic"),
      N_Shale_Siliceous_Barren = sum(hg == "Shale_Siliceous_Barren"),
      N_Wetland_Seep = sum(hg == "Wetland_Seep"),
      stringsAsFactors = FALSE
    )
  })
  sum_df <- do.call(rbind, rows_out)

  # Independent concordance test across georeferenced spatial groups with classified habitat text
  geo_ok <- has_geo & (grp != "Ungeoreferenced_Vouchers") & (grp != "Georeferenced_Unassigned") & (h_cls != "Unclassified")
  fisher_p <- NA_real_; cramers_v <- NA_real_
  if (sum(geo_ok) >= 10L) {
    tb <- table(grp[geo_ok], h_cls[geo_ok])
    tb <- tb[rowSums(tb) >= 2L, colSums(tb) >= 2L, drop = FALSE]
    if (nrow(tb) >= 2L && ncol(tb) >= 2L) {
      ft <- tryCatch(stats::fisher.test(tb, simulate.p.value = TRUE, B = 2000L), error = function(e) NULL)
      if (!is.null(ft) && is.finite(ft$p.value)) fisher_p <- round(as.numeric(ft$p.value), 5)
      cs <- tryCatch(suppressWarnings(stats::chisq.test(tb, correct = FALSE)), error = function(e) NULL)
      if (!is.null(cs) && is.finite(cs$statistic)) {
        k_min <- min(nrow(tb) - 1L, ncol(tb) - 1L)
        cramers_v <- round(sqrt(as.numeric(cs$statistic) / (sum(tb) * max(1L, k_min))), 4)
      }
    }
  }
  sum_df$Corroboration_Fisher_p <- rep(fisher_p, nrow(sum_df))
  sum_df$Corroboration_Cramers_V <- rep(cramers_v, nrow(sum_df))

  if (!is.null(output_csv) && nzchar(output_csv) && !isTRUE(demo)) {
    dir.create(dirname(output_csv), recursive = TRUE, showWarnings = FALSE)
    tmp_p <- paste0(output_csv, ".tmp")
    utils::write.csv(sum_df, tmp_p, row.names = FALSE)
    file.rename(tmp_p, output_csv)
  }
  list(summary_df = sum_df, fisher_p = fisher_p, cramers_v = cramers_v)
}
