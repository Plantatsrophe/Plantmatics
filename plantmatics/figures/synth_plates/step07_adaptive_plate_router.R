#!/usr/bin/env Rscript
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/figures/synth_plates/step07_adaptive_plate_router.R
# Dynamic Slot-Substituted 300-DPI Synthesis Plate Composer:
#   - Zero empty placeholder panels (auto-compacts to 1x1, 1x2, 2x2, or 2x3)
#   - Supports custom per-taxon hex overrides & Okabe-Ito / Paul Tol / Monochrome
#   - Automated pipeline exports strictly 300-DPI PNG (0 PDF outputs)
#   - On-demand GUI journal exports: PNG (300 DPI), SVG, or 300-DPI LZW TIFF
# Pure POSIX ERE compliant.
# ==============================================================================

for (.dep_ap in c(
  "plantmatics/figures/shared/theme_plantmatics_pub.R",
  "plantmatics/figures/shared/basemap_global_adaptive.R"
)) {
  if (file.exists(.dep_ap)) tryCatch(source(.dep_ap), error = function(e) NULL)
}

.AP_PALETTES <- list(
  okabe_ito = c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#332288", "#882255", "#117733", "#44AA99"),
  paul_tol_muted = c("#332288", "#88CCEE", "#44AA99", "#117733", "#999933", "#DDCC77", "#CC6677", "#882255", "#AA4499", "#661100"),
  monochrome_print = c("#111827", "#4B5563", "#6B7280", "#9CA3AF", "#374151", "#1F2937", "#030712", "#52525B", "#71717A", "#27272A")
)

.AP_STREAM_COLORS <- c(
  "DIVERGENT" = "#6D28D9", "PARTIAL" = "#E69F00",
  "NESTED" = "#0072B2", "HYBRID" = "#D55E00", "MISSING" = "#F1F5F9"
)

resolve_adaptive_palette_r <- function(taxa, palette_id = "okabe_ito", taxon_color_overrides = NULL) {
  tx_u <- sort(unique(trimws(as.character(taxa))))
  tx_u <- tx_u[!is.na(tx_u) & nzchar(tx_u)]
  if (length(tx_u) == 0L) return(character(0))
  pid <- tolower(trimws(as.character(if (is.null(palette_id)) "okabe_ito" else palette_id)))
  sw <- .AP_PALETTES[[pid]]
  if (is.null(sw)) sw <- .AP_PALETTES[["okabe_ito"]]
  ov <- if (is.list(taxon_color_overrides)) unlist(taxon_color_overrides) else if (is.character(taxon_color_overrides)) taxon_color_overrides else character(0)
  out <- stats::setNames(character(length(tx_u)), tx_u)
  for (i in seq_along(tx_u)) {
    tk <- tx_u[i]
    hx <- if (tk %in% names(ov)) trimws(as.character(ov[[tk]])) else ""
    if (grepl("^#[0-9A-Fa-f]{6}$", hx)) {
      out[[tk]] <- toupper(hx)
    } else {
      out[[tk]] <- sw[((i - 1L) %% length(sw)) + 1L]
    }
  }
  out
}

export_adaptive_plate_format <- function(plate, out_path, format = "png", width = 12.0, height = 8.5, dpi = 300L) {
  fmt <- tolower(trimws(as.character(format)[1L]))
  if (fmt == "pdf" || !(fmt %in% c("png", "svg", "tiff"))) fmt <- "png"
  dst <- trimws(as.character(out_path)[1L])
  if (!nzchar(dst)) return(invisible(""))
  if (grepl("\\.pdf$", dst, ignore.case = TRUE)) dst <- sub("\\.pdf$", paste0(".", fmt), dst, ignore.case = TRUE)
  dir.create(dirname(dst), recursive = TRUE, showWarnings = FALSE)
  if (identical(fmt, "png") && exists("save_packera_png_300", mode = "function")) {
    return(save_packera_png_300(plate, dst, width = width, height = height, dpi = as.integer(dpi)))
  }
  tmp <- paste0(dst, ".", Sys.getpid(), ".tmp")
  ok <- tryCatch({
    if (identical(fmt, "svg")) {
      if (requireNamespace("svglite", quietly = TRUE)) {
        svglite::svglite(file = tmp, width = width, height = height, bg = "white")
      } else {
        grDevices::svg(filename = tmp, width = width, height = height, bg = "white")
      }
      print(plate); grDevices::dev.off(); TRUE
    } else if (identical(fmt, "tiff")) {
      if (requireNamespace("ragg", quietly = TRUE)) {
        ragg::agg_tiff(filename = tmp, width = width, height = height, units = "in", res = as.integer(dpi), compression = "lzw", background = "white")
      } else {
        grDevices::tiff(filename = tmp, width = width, height = height, units = "in", res = as.integer(dpi), compression = "lzw", bg = "white")
      }
      print(plate); grDevices::dev.off(); TRUE
    } else {
      grDevices::png(filename = tmp, width = width, height = height, units = "in", res = as.integer(dpi), bg = "white")
      print(plate); grDevices::dev.off(); TRUE
    }
  }, error = function(e) {
    warning("export_adaptive_plate_format error: ", e$message); FALSE
  })
  if (isTRUE(ok) && file.exists(tmp) && file.info(tmp)$size > 0) {
    file.rename(tmp, dst)
  } else if (file.exists(tmp)) {
    unlink(tmp, force = TRUE)
  }
  invisible(dst)
}

.ap_theme <- function(base_size = 9.8) {
  ggplot2::theme_bw(base_size = base_size, base_family = "sans") +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = base_size + 0.9, color = "#0F172A"),
      plot.subtitle = ggplot2::element_text(size = base_size - 1.1, color = "#475569"),
      panel.border = ggplot2::element_blank(),
      axis.line = ggplot2::element_line(color = "#475569", linewidth = 0.48),
      legend.position = "bottom",
      legend.title = ggplot2::element_text(size = base_size - 0.8, face = "bold"),
      legend.text = ggplot2::element_text(size = base_size - 1.2)
    )
}

.build_adaptive_slot_morph_gg <- function(ref_df, ent_df, morph_source, pal_sp, base_size = 9.8, scale_calibrated_mm = TRUE) {
  axes_map <- list(
    supervised_cda = list(x = "can1", y = "can2", xl = "Canonical Variate 1 (Can1)", yl = "Canonical Variate 2 (Can2)", ttl = "A. Supervised CDA Morphospace"),
    procrustes_gpa = list(x = "GPA_PC1", y = "GPA_PC2", xl = "Procrustes GPA PC1", yl = "Procrustes GPA PC2", ttl = "A. Procrustes GPA Shape Tangent Space"),
    mixed_famd_gower = list(x = "FAMD_1", y = "FAMD_2", xl = "FAMD / Gower Dimension 1", yl = "FAMD / Gower Dimension 2", ttl = "A. Mixed Continuous + Discrete FAMD Space"),
    efa_harmonics = list(x = "PC1", y = "PC2", xl = "Elliptical Fourier PC1", yl = "Elliptical Fourier PC2", ttl = "A. Elliptical Fourier Morphospace"),
    ect_topology = list(x = "ECT_PC1", y = "ECT_PC2", xl = "Topological ECT PC1", yl = "Topological ECT PC2", ttl = "A. Topological ECT Morphospace")
  )
  spec <- axes_map[[morph_source]]
  if (is.null(spec)) spec <- axes_map[["supervised_cda"]]
  x_c <- spec$x; y_c <- spec$y
  if (!is.data.frame(ref_df) || !(x_c %in% names(ref_df)) || !(y_c %in% names(ref_df))) {
    for (cand in axes_map) {
      if (is.data.frame(ref_df) && cand$x %in% names(ref_df) && cand$y %in% names(ref_df)) {
        spec <- cand; x_c <- cand$x; y_c <- cand$y; break
      }
    }
  }
  d <- if (is.data.frame(ref_df) && x_c %in% names(ref_df) && y_c %in% names(ref_df)) {
    dd <- data.frame(
      mx = suppressWarnings(as.numeric(ref_df[[x_c]])),
      my = suppressWarnings(as.numeric(ref_df[[y_c]])),
      taxon = trimws(as.character(ref_df$species_standardized)),
      stringsAsFactors = FALSE
    )
    dd[is.finite(dd$mx) & is.finite(dd$my) & nzchar(dd$taxon), , drop = FALSE]
  } else data.frame()
  if (nrow(d) < 2L) return(NULL)
  sub_txt <- if (isTRUE(scale_calibrated_mm)) "Calibrated metric & shape space | Per-taxon palette locked" else "Scale Firewall active (pixel-only shape; mm size skipped)"
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$mx, y = .data$my, color = .data$taxon)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dotted", color = "#CBD5E1", linewidth = 0.35) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dotted", color = "#CBD5E1", linewidth = 0.35) +
    ggplot2::geom_point(shape = 1L, size = 2.3, stroke = 0.85, alpha = 0.88) +
    ggplot2::scale_color_manual(values = pal_sp, name = "Taxon") +
    .ap_theme(base_size) +
    ggplot2::labs(title = spec$ttl, subtitle = sub_txt, x = spec$xl, y = spec$yl)
  p
}

.build_adaptive_slot_geo_eco_gg <- function(ref_df, ent_df, eco_source, pal_sp, base_size = 9.8, soil_df = NULL) {
  # Custom Soil NMDS when non-georeferenced soil table is active
  if (identical(eco_source, "custom_soil_permanova") && is.data.frame(soil_df) && all(c("nmds1", "nmds2") %in% names(soil_df))) {
    sd <- soil_df[is.finite(as.numeric(soil_df$nmds1)) & is.finite(as.numeric(soil_df$nmds2)), , drop = FALSE]
    if (nrow(sd) >= 3L) {
      tx_col <- intersect(c("species_standardized", "taxon", "novel_entity_id"), names(sd))[1L]
      sd$grp <- if (!is.na(tx_col)) as.character(sd[[tx_col]]) else "Sample"
      return(
        ggplot2::ggplot(sd, ggplot2::aes(x = as.numeric(.data$nmds1), y = as.numeric(.data$nmds2), color = .data$grp)) +
          ggplot2::geom_point(shape = 1L, size = 2.5, stroke = 0.9) +
          ggplot2::scale_color_manual(values = pal_sp, name = "Taxon") +
          .ap_theme(base_size) +
          ggplot2::labs(title = "B. Custom Soil & Habitat NMDS Ordination", subtitle = "PERMANOVA habitat contrast (non-georeferenced fallback)", x = "NMDS 1", y = "NMDS 2")
      )
    }
  }
  lo_r <- if (is.data.frame(ref_df) && "decimalLongitude" %in% names(ref_df)) suppressWarnings(as.numeric(ref_df$decimalLongitude)) else numeric(0)
  la_r <- if (is.data.frame(ref_df) && "decimalLatitude" %in% names(ref_df)) suppressWarnings(as.numeric(ref_df$decimalLatitude)) else numeric(0)
  lo_e <- if (is.data.frame(ent_df) && "decimalLongitude" %in% names(ent_df)) suppressWarnings(as.numeric(ent_df$decimalLongitude)) else numeric(0)
  la_e <- if (is.data.frame(ent_df) && "decimalLatitude" %in% names(ent_df)) suppressWarnings(as.numeric(ent_df$decimalLatitude)) else numeric(0)
  all_lo <- c(lo_r, lo_e); all_la <- c(la_r, la_e)
  ok <- is.finite(all_lo) & is.finite(all_la)
  if (!any(ok)) return(NULL)
  m_ctx <- build_global_projected_basemap_gg(all_lo[ok], all_la[ok])
  pm <- m_ctx$plot
  if (is.data.frame(ref_df) && all(c("decimalLongitude", "decimalLatitude", "species_standardized") %in% names(ref_df))) {
    rp <- project_global_lonlat_points_r(ref_df, m_ctx)
    if (nrow(rp) > 0L) {
      pm <- pm + ggplot2::geom_point(
        data = rp, ggplot2::aes(x = .data$map_x, y = .data$map_y, color = .data$species_standardized),
        shape = 1L, size = 2.0, stroke = 0.8, alpha = 0.82, inherit.aes = FALSE
      ) + ggplot2::scale_color_manual(values = pal_sp, name = "Taxon")
    }
  }
  if (is.data.frame(ent_df) && all(c("decimalLongitude", "decimalLatitude", "novel_entity_id") %in% names(ent_df))) {
    ep <- project_global_lonlat_points_r(ent_df, m_ctx)
    if (nrow(ep) > 0L) {
      pm <- pm + ggplot2::geom_point(
        data = ep, ggplot2::aes(x = .data$map_x, y = .data$map_y),
        shape = 23L, size = 3.6, fill = "#6D28D9", color = "#0F172A", stroke = 0.85, inherit.aes = FALSE
      )
    }
  }
  pm + .ap_theme(base_size) +
    ggplot2::theme(panel.background = ggplot2::element_rect(fill = "#EEF4F8", color = NA), axis.line = ggplot2::element_blank()) +
    ggplot2::labs(
      title = "B. Global Equal-Area Distribution Map",
      subtitle = sprintf("Auto-projected %s | Diamonds = candidate entities", m_ctx$crs_spec$crs_label),
      x = NULL, y = NULL
    )
}

.build_adaptive_slot_consensus_gg <- function(ent_df, active_streams = NULL, base_size = 9.8) {
  if (!is.data.frame(ent_df) || nrow(ent_df) == 0L) return(NULL)
  all_cols <- list(
    Morphology = c("Morph", "stream_morphology"),
    Ecology = c("Eco", "stream_ecology"),
    Phenology = c("Pheno", "stream_phenology"),
    Genomics = c("Geno", "stream_phylogenomics"),
    Cytology = c("Cyto", "stream_cytology")
  )
  keep_keys <- if (!is.null(active_streams) && length(active_streams) > 0L) {
    intersect(as.character(active_streams), names(all_cols))
  } else {
    names(all_cols)[vapply(names(all_cols), function(k) {
      cn <- all_cols[[k]][2L]
      (cn %in% names(ent_df)) && any(as.character(ent_df[[cn]]) != "MISSING", na.rm = TRUE)
    }, logical(1L))]
  }
  if (length(keep_keys) == 0L) keep_keys <- c("Morphology")
  ent_df$row_lbl <- sprintf("%s (%s)", as.character(ent_df$novel_entity_id), as.character(ent_df$consensus_fraction))
  tiles <- do.call(rbind, lapply(seq_along(keep_keys), function(ci) {
    k <- keep_keys[ci]; cn <- all_cols[[k]][2L]
    vals <- if (cn %in% names(ent_df)) as.character(ent_df[[cn]]) else rep("MISSING", nrow(ent_df))
    vals[is.na(vals) | !nzchar(vals)] <- "MISSING"
    st_txt <- ifelse(vals == "MISSING", "MISS", ifelse(vals == "DIVERGENT", "DIV", ifelse(vals == "HYBRID", "HYB", substr(vals, 1L, 4L))))
    data.frame(row_lbl = ent_df$row_lbl, x_pos = as.numeric(ci), status = vals, txt = st_txt, stringsAsFactors = FALSE)
  }))
  tiles$row_lbl <- factor(tiles$row_lbl, levels = rev(unique(ent_df$row_lbl)))
  tiles$tcol <- ifelse(tiles$status == "MISSING", "#64748B", ifelse(tiles$status == "PARTIAL", "#0F172A", "#FFFFFF"))
  lbls <- vapply(keep_keys, function(k) all_cols[[k]][1L], character(1L))
  ggplot2::ggplot(tiles, ggplot2::aes(x = .data$x_pos, y = .data$row_lbl, fill = .data$status)) +
    ggplot2::geom_tile(width = 0.88, height = 0.84, color = "white", linewidth = 0.65) +
    ggplot2::geom_text(ggplot2::aes(label = .data$txt, color = .data$tcol), fontface = "bold", size = 3.0, show.legend = FALSE) +
    ggplot2::scale_color_identity() +
    ggplot2::scale_x_continuous(breaks = seq_along(keep_keys), labels = lbls) +
    ggplot2::scale_fill_manual(values = .AP_STREAM_COLORS, name = "Stream Verdict") +
    .ap_theme(base_size) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(), axis.line = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank()) +
    ggplot2::labs(
      title = sprintf("C. Dynamic %d-Stream Evidence Consensus", length(keep_keys)),
      subtitle = "Columns adapt strictly to active streams (zero empty columns)",
      x = NULL, y = NULL
    )
}

.build_adaptive_slot_mol_or_key_gg <- function(ent_df, molecular_tier, base_size = 9.8, key_chars_df = NULL, barcode_df = NULL, fst_df = NULL) {
  if (identical(molecular_tier, "single_locus_barcode_asap_ptp") && is.data.frame(barcode_df) && nrow(barcode_df) > 0L) {
    bd <- barcode_df
    bd$lbl <- as.character(bd[[intersect(c("novel_entity_id", "taxon", "entity_id"), names(bd))[1L]]])
    bd$val <- suppressWarnings(as.numeric(bd[[intersect(c("barcode_gap_k2p", "ptp_support"), names(bd))[1L]]]))
    bd <- bd[is.finite(bd$val), , drop = FALSE]
    if (nrow(bd) > 0L) {
      return(
        ggplot2::ggplot(bd, ggplot2::aes(x = .data$val, y = stats::reorder(.data$lbl, .data$val))) +
          ggplot2::geom_col(fill = "#0D9488", width = 0.56, color = "#0F172A", linewidth = 0.3) +
          ggplot2::geom_vline(xintercept = 0.02, linetype = "dashed", color = "#DC2626", linewidth = 0.55) +
          .ap_theme(base_size) +
          ggplot2::labs(title = "D. Single-Locus Barcode Gap (ASAP / PTP)", subtitle = "Single-locus guardrail active: nuclear multi-locus corroboration required", x = "K2P Genetic Distance / Barcode Gap", y = NULL)
      )
    }
  }
  if (identical(molecular_tier, "popgen_fst_ssr_aflp") && is.data.frame(fst_df) && nrow(fst_df) > 0L) {
    fd <- fst_df
    fd$lbl <- as.character(fd[[intersect(c("novel_entity_id", "taxon", "entity_id"), names(fd))[1L]]])
    fd$val <- suppressWarnings(as.numeric(fd[[intersect(c("fst_vs_sister", "pairwise_fst", "nei_d_vs_sister"), names(fd))[1L]]]))
    fd <- fd[is.finite(fd$val), , drop = FALSE]
    if (nrow(fd) > 0L) {
      return(
        ggplot2::ggplot(fd, ggplot2::aes(x = .data$val, y = stats::reorder(.data$lbl, .data$val))) +
          ggplot2::geom_col(fill = "#2563EB", width = 0.56, color = "#0F172A", linewidth = 0.3) +
          ggplot2::geom_vline(xintercept = 0.25, linetype = "dashed", color = "#059669", linewidth = 0.55) +
          .ap_theme(base_size) +
          ggplot2::labs(title = "D. Population Genetic Differentiation (Fst)", subtitle = "Multi-locus nuclear pairwise differentiation vs. nearest sister", x = "Pairwise Fst", y = NULL)
      )
    }
  }
  if (identical(molecular_tier, "multilocus_coalescent_gdi") && is.data.frame(ent_df) && "coalescent_gdi" %in% names(ent_df)) {
    gd <- ent_df[is.finite(suppressWarnings(as.numeric(ent_df$coalescent_gdi))), , drop = FALSE]
    if (nrow(gd) > 0L) {
      gd$gv <- as.numeric(gd$coalescent_gdi)
      return(
        ggplot2::ggplot(gd, ggplot2::aes(x = .data$gv, y = stats::reorder(.data$novel_entity_id, .data$gv))) +
          ggplot2::geom_col(fill = "#6D28D9", width = 0.56, color = "#0F172A", linewidth = 0.3) +
          ggplot2::geom_vline(xintercept = 0.70, linetype = "dashed", color = "#059669", linewidth = 0.55) +
          ggplot2::scale_x_continuous(limits = c(0, 1.05)) +
          .ap_theme(base_size) +
          ggplot2::labs(title = "D. Coalescent Genealogical Divergence (gdi)", subtitle = "Multi-locus MSC delimitation (> 0.70 distinct species)", x = "Coalescent gdi", y = NULL)
      )
    }
  }
  # Unsequenced fallback: Top Ranked Diagnostic Key Characters (ZERO empty boxes!)
  if (is.data.frame(key_chars_df) && nrow(key_chars_df) > 0L) {
    kd <- utils::head(key_chars_df, 8L)
    nm_c <- intersect(c("character", "trait", "feature"), names(kd))[1L]
    sc_c <- intersect(c("importance", "diagnostic_power", "effect_size", "score"), names(kd))[1L]
    if (!is.na(nm_c) && !is.na(sc_c)) {
      kd$cname <- as.character(kd[[nm_c]]); kd$cval <- suppressWarnings(as.numeric(kd[[sc_c]]))
      kd <- kd[is.finite(kd$cval), , drop = FALSE]
      if (nrow(kd) > 0L) {
        return(
          ggplot2::ggplot(kd, ggplot2::aes(x = .data$cval, y = stats::reorder(.data$cname, .data$cval))) +
            ggplot2::geom_col(fill = "#0F766E", width = 0.60, color = "#0F172A", linewidth = 0.3) +
            .ap_theme(base_size) +
            ggplot2::labs(title = "D. Top Ranked Diagnostic Key Characters", subtitle = "Auto-substituted for unsequenced cohort (zero empty panels)", x = "Diagnostic Separation Power", y = NULL)
        )
      }
    }
  }
  NULL
}

render_adaptive_synthesis_plate <- function(
  ref_df, nov_v_df = NULL, ent_df = NULL, out_path = "Figure_Adaptive_Synthesis.png",
  manifest = NULL, figure_plan = NULL, format = "png",
  key_chars_df = NULL, barcode_df = NULL, fst_df = NULL, soil_df = NULL
) {
  if (!requireNamespace("ggplot2", quietly = TRUE) || !requireNamespace("patchwork", quietly = TRUE)) return(invisible(""))
  man <- if (is.list(manifest)) manifest else list()
  plan <- if (is.list(figure_plan)) figure_plan else list()
  target_genus <- if (!is.null(man$target_genus) && nzchar(man$target_genus)) as.character(man$target_genus) else "Plantmatics"
  morph_src <- if (!is.null(man$primary_morph_source)) as.character(man$primary_morph_source) else "supervised_cda"
  eco_src <- if (!is.null(man$primary_eco_source)) as.character(man$primary_eco_source) else "spatial_rf_edaphic"
  mol_tier <- if (!is.null(man$molecular_tier)) as.character(man$molecular_tier) else "none"
  scale_ok <- if (!is.null(man$scale_calibrated_mm)) isTRUE(man$scale_calibrated_mm) else TRUE
  act_streams <- if (!is.null(man$active_streams)) as.character(man$active_streams) else NULL

  size_p <- if (is.list(plan$journal_preset)) plan$journal_preset else list(width_in = 12.0, height_in = 8.5, base_font_pt = 9.8, dpi = 300L)
  base_pt <- as.numeric(if (!is.null(size_p$base_font_pt)) size_p$base_font_pt else 9.8)
  w_in <- as.numeric(if (!is.null(size_p$width_in)) size_p$width_in else 12.0)
  h_in <- as.numeric(if (!is.null(size_p$height_in)) size_p$height_in else 8.5)
  dpi_v <- as.integer(if (!is.null(size_p$dpi)) size_p$dpi else 300L)

  all_taxa <- unique(c(
    if (is.data.frame(ref_df) && "species_standardized" %in% names(ref_df)) as.character(ref_df$species_standardized) else character(0),
    if (is.data.frame(ent_df) && "target_parent_or_sister" %in% names(ent_df)) as.character(ent_df$target_parent_or_sister) else character(0)
  ))
  pal_sp <- resolve_adaptive_palette_r(all_taxa, palette_id = plan$palette_id, taxon_color_overrides = plan$taxon_palette)

  slot_ids <- if (is.list(plan$slots) && length(plan$slots) > 0L) {
    vapply(plan$slots, function(s) as.character(s$slot_id), character(1L))
  } else {
    c("slot_morph", "slot_geo_eco", "slot_consensus", "slot_molecular_or_key")
  }

  panels <- list()
  if ("slot_morph" %in% slot_ids) {
    p1 <- .build_adaptive_slot_morph_gg(ref_df, ent_df, morph_src, pal_sp, base_size = base_pt, scale_calibrated_mm = scale_ok)
    if (!is.null(p1)) panels[[length(panels) + 1L]] <- p1
  }
  if ("slot_geo_eco" %in% slot_ids) {
    p2 <- .build_adaptive_slot_geo_eco_gg(ref_df, ent_df, eco_src, pal_sp, base_size = base_pt, soil_df = soil_df)
    if (!is.null(p2)) panels[[length(panels) + 1L]] <- p2
  }
  if ("slot_consensus" %in% slot_ids) {
    p3 <- .build_adaptive_slot_consensus_gg(ent_df, active_streams = act_streams, base_size = base_pt)
    if (!is.null(p3)) panels[[length(panels) + 1L]] <- p3
  }
  if ("slot_molecular_or_key" %in% slot_ids) {
    p4 <- .build_adaptive_slot_mol_or_key_gg(ent_df, mol_tier, base_size = base_pt, key_chars_df = key_chars_df, barcode_df = barcode_df, fst_df = fst_df)
    if (!is.null(p4)) panels[[length(panels) + 1L]] <- p4
  }
  if (length(panels) == 0L) return(invisible(""))

  ncol_g <- if (length(panels) == 1L) 1L else if (length(panels) <= 4L) 2L else 3L
  plate <- patchwork::wrap_plots(panels, ncol = ncol_g) +
    patchwork::plot_annotation(
      title = sprintf("Adaptive Integrative Synthesis: %s", target_genus),
      subtitle = sprintf("Mode: %s | Active panels: %d (zero empty slots)", ifelse(!is.null(man$evolutionary_mode), man$evolutionary_mode, "bifurcating_sexual_msc"), length(panels)),
      theme = ggplot2::theme(
        plot.title = ggplot2::element_text(face = "bold", size = base_pt + 2.2, color = "#0F172A"),
        plot.subtitle = ggplot2::element_text(size = base_pt - 0.5, color = "#475569")
      )
    )
  export_adaptive_plate_format(plate, out_path, format = format, width = w_in, height = h_in, dpi = dpi_v)
}

if (sys.nframe() == 0L) {
  args_c <- commandArgs(trailingOnly = TRUE)
  sp_idx <- which(args_c == "--spec-json")
  if (length(sp_idx) == 1L && sp_idx < length(args_c) && requireNamespace("jsonlite", quietly = TRUE)) {
    spec_obj <- jsonlite::fromJSON(args_c[sp_idx + 1L], simplifyVector = FALSE)
    to_df <- function(lst) {
      if (is.null(lst) || length(lst) == 0L) return(NULL)
      do.call(rbind, lapply(lst, function(r) as.data.frame(lapply(r, function(v) if (is.null(v)) NA else v), stringsAsFactors = FALSE)))
    }
    out_f <- render_adaptive_synthesis_plate(
      ref_df = to_df(spec_obj$ref_rows),
      ent_df = to_df(spec_obj$entity_rows),
      out_path = as.character(spec_obj$out_path),
      manifest = spec_obj$manifest,
      figure_plan = spec_obj$figure_plan,
      format = as.character(if (!is.null(spec_obj$format)) spec_obj$format else "png"),
      key_chars_df = to_df(spec_obj$key_chars_rows),
      barcode_df = to_df(spec_obj$barcode_rows),
      fst_df = to_df(spec_obj$fst_rows),
      soil_df = to_df(spec_obj$soil_rows)
    )
    cat(sprintf("RENDERED:%s\n", out_f))
  }
}
