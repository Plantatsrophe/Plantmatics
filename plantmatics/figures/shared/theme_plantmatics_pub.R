if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# [WORKER1_MODULAR_FACADE]
# Module: plantmatics/figures/shared/theme_plantmatics_pub.R (300-DPI PNG theme, hollow scales & ICN labels)

if (!exists("env_plantmatics_get", mode = "function")) {
  env_plantmatics_get <- function(p_key, k_key = NULL, unset = "") {
    if (is.null(k_key) || !nzchar(k_key)) {
      k_key <- sub("^PLANTMATICS_", "PACKERA_", p_key)
    }
    v <- Sys.getenv(p_key, unset = "")
    if (nzchar(trimws(v))) return(v)
    v2 <- Sys.getenv(k_key, unset = "")
    if (nzchar(trimws(v2))) return(v2)
    unset
  }
}

normalize_png_path <- function(out_path) {
  if (is.null(out_path) || !nzchar(trimws(as.character(out_path)))) return("")
  p <- trimws(as.character(out_path))
  if (grepl("\\.pdf$", p, ignore.case = TRUE)) {
    p <- sub("\\.pdf$", ".png", p, ignore.case = TRUE)
  } else if (!grepl("\\.png$", p, ignore.case = TRUE)) {
    p <- paste0(p, ".png")
  }
  p
}

save_packera_png_300 <- function(plot_or_fn, out_path, width = 12.5, height = 8.0, dpi = 300L, also_copy_to = NULL) {
  png_final <- normalize_png_path(out_path)
  if (!nzchar(png_final)) return(invisible(""))
  if (if (exists("is_packera_skip_figures", mode = "function")) is_packera_skip_figures() else identical(trimws(env_plantmatics_get("PLANTMATICS_SKIP_FIGURES")), "1")) {
    return(invisible(png_final))
  }
  fdir <- dirname(png_final)
  dir.create(fdir, recursive = TRUE, showWarnings = FALSE)
  stem <- tools::file_path_sans_ext(basename(png_final))
  png_tmp <- file.path(fdir, sprintf(".%s_%d.png.tmp", stem, Sys.getpid()))
  stale_pdf <- file.path(fdir, paste0(stem, ".pdf"))

  open_png_device <- function(target_file) {
    if (requireNamespace("ragg", quietly = TRUE)) {
      ragg::agg_png(filename = target_file, width = width, height = height, units = "in", res = dpi, background = "white")
      return(TRUE)
    }
    ok_cairo <- tryCatch({
      grDevices::png(filename = target_file, width = width, height = height, units = "in", res = dpi, bg = "white", type = "cairo")
      TRUE
    }, error = function(e) FALSE, warning = function(w) FALSE)
    if (!isTRUE(ok_cairo)) {
      grDevices::png(filename = target_file, width = width, height = height, units = "in", res = dpi, bg = "white")
    }
    TRUE
  }

  prev_dev <- grDevices::dev.cur()
  opened_dev <- NA_integer_
  ok_render <- tryCatch({
    open_png_device(png_tmp)
    opened_dev <- grDevices::dev.cur()
    if (is.function(plot_or_fn)) {
      res_p <- plot_or_fn()
      if (inherits(res_p, "gg") || inherits(res_p, "ggplot") || inherits(res_p, "patchwork")) {
        print(res_p)
      }
    } else {
      print(plot_or_fn)
    }
    TRUE
  }, error = function(e) {
    warning("save_packera_png_300 warning (", basename(png_final), "): ", e$message)
    FALSE
  }, finally = {
    if (is.finite(opened_dev) && opened_dev > 1L && opened_dev != prev_dev && opened_dev %in% grDevices::dev.list()) {
      tryCatch(grDevices::dev.off(opened_dev), error = function(e) NULL)
    }
    if (prev_dev > 1L && prev_dev %in% grDevices::dev.list()) {
      tryCatch(grDevices::dev.set(prev_dev), error = function(e) NULL)
    }
  })

  if (isTRUE(ok_render) && file.exists(png_tmp) && file.info(png_tmp)$size > 0) {
    file.rename(png_tmp, png_final)
    if (file.exists(stale_pdf)) unlink(stale_pdf, force = TRUE)
    if (!is.null(also_copy_to)) {
      for (cp_raw in as.character(also_copy_to)) {
        cp_png <- normalize_png_path(cp_raw)
        if (nzchar(cp_png) && normalizePath(cp_png, mustWork = FALSE) != normalizePath(png_final, mustWork = FALSE)) {
          dir.create(dirname(cp_png), recursive = TRUE, showWarnings = FALSE)
          cp_tmp <- paste0(cp_png, ".", Sys.getpid(), ".tmp")
          if (isTRUE(file.copy(png_final, cp_tmp, overwrite = TRUE))) file.rename(cp_tmp, cp_png)
          cp_stale_pdf <- sub("\\.png$", ".pdf", cp_png, ignore.case = TRUE)
          if (cp_stale_pdf != cp_png && file.exists(cp_stale_pdf)) unlink(cp_stale_pdf, force = TRUE)
        }
      }
    }
  } else if (file.exists(png_tmp)) {
    unlink(png_tmp, force = TRUE)
  }
  invisible(png_final)
}

resolve_taxon_or_rank_vector <- function(df, group_col = NULL) {
  n <- nrow(df)
  if (n == 0L) return(character(0))
  base_v <- if (!is.null(group_col) && !identical(group_col, "infraspecific_taxon") && group_col %in% names(df)) {
    as.character(df[[group_col]])
  } else if ("species_standardized" %in% names(df)) {
    as.character(df$species_standardized)
  } else if ("scientificName" %in% names(df)) {
    as.character(df$scientificName)
  } else {
    rep("Unknown", n)
  }
  base_v[is.na(base_v) | !nzchar(trimws(base_v))] <- "Unknown"
  base_v <- trimws(base_v)
  is_spnov_b <- grepl("^[A-Z][a-z]+[[:space:]]+sp\\.?([[:space:]]+nov\\.?)?$", base_v, ignore.case = TRUE)
  if (any(is_spnov_b) && length(unique(base_v[base_v != "Unknown" & !is_spnov_b])) >= 2L) base_v[is_spnov_b] <- "Unknown"

  # Append infraspecific rank (var. / subsp. / f.) ONLY when explicitly requested via group_col = "infraspecific_taxon"
  if ("infraspecific_taxon" %in% names(df) && identical(group_col, "infraspecific_taxon")) {
    inf_v <- trimws(as.character(df$infraspecific_taxon))
    has_inf <- !is.na(inf_v) & nzchar(inf_v) & !(tolower(inf_v) %in% c("na", "none", "null", "unknown"))
    if (any(has_inf)) {
      for (i in which(has_inf)) {
        b_i <- base_v[i]
        if (!grepl("^[A-Z][a-z]+[[:space:]]+", b_i) || grepl("(^|[[:space:]])(subsp\\.|var\\.|f\\.)[[:space:]]+", b_i, ignore.case = TRUE)) next
        iv <- inf_v[i]
        if (grepl("^(subsp\\.?|ssp\\.?|var\\.?|f\\.?|forma)[[:space:]]+", iv, ignore.case = TRUE)) {
          iv_clean <- sub("^(subsp|ssp)\\.?[[:space:]]+", "subsp. ", iv, ignore.case = TRUE)
          iv_clean <- sub("^var\\.?[[:space:]]+", "var. ", iv_clean, ignore.case = TRUE)
          iv_clean <- sub("^(f|forma)\\.?[[:space:]]+", "f. ", iv_clean, ignore.case = TRUE)
          base_v[i] <- paste(b_i, iv_clean)
        } else if (grepl("^[a-z][a-z-]+$", tolower(iv))) {
          ep <- strsplit(b_i, "[[:space:]]+")[[1L]]
          if (length(ep) >= 2L && tolower(iv) != tolower(ep[2L])) {
            base_v[i] <- paste0(b_i, " var. ", tolower(iv))
          }
        }
      }
    }
  }
  base_v
}

resolve_plot_group_labels <- function(df, cda_res = NULL, gmm_res = NULL, group_col = NULL) {
  if (is.null(df) || nrow(df) == 0L) return(character(0))
  if (!is.null(group_col) && is.character(group_col) && length(group_col) == 1L && group_col %in% names(df)) {
    return(resolve_taxon_or_rank_vector(df, group_col = group_col))
  }
  if (exists("resolve_plot_group_column", mode = "function")) {
    gv <- tryCatch(resolve_plot_group_column(df, cda_res = cda_res, gmm_res = gmm_res), error = function(e) NULL)
    if (is.list(gv) && !is.null(gv$col)) {
      return(resolve_taxon_or_rank_vector(df, group_col = gv$col))
    }
    if (is.character(gv) && length(gv) == nrow(df)) {
      gv_clean <- trimws(gv)
      gv_clean[is.na(gv_clean) | !nzchar(gv_clean)] <- "Unknown"
      is_spnov_g <- grepl("^[A-Z][a-z]+[[:space:]]+sp\\.?([[:space:]]+nov\\.?)?$", gv_clean, ignore.case = TRUE)
      if (any(is_spnov_g) && length(unique(gv_clean[gv_clean != "Unknown" & !is_spnov_g])) >= 2L) gv_clean[is_spnov_g] <- "Unknown"
      non_unk <- gv_clean[gv_clean != "Unknown"]
      if (length(non_unk) > 0L && all(grepl("^Packera[[:space:]]+", non_unk)) && "infraspecific_taxon" %in% names(df)) {
        tmp_df <- df
        tmp_df$.__tmp_base_sp <- gv_clean
        return(resolve_taxon_or_rank_vector(tmp_df, group_col = ".__tmp_base_sp"))
      }
      return(gv_clean)
    }
  }
  resolve_taxon_or_rank_vector(df)
}

theme_plantmatics_pub <- function(base_size = 11.8) {
  ggplot2::theme_bw(base_size = base_size, base_family = "sans") +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = base_size + 1.1, hjust = 0, color = "#111827"),
      plot.subtitle = ggplot2::element_text(size = base_size - 0.9, hjust = 0, color = "#4B5563"),
      axis.title = ggplot2::element_text(face = "bold", size = base_size - 0.2, color = "#1F2937"),
      axis.text = ggplot2::element_text(size = base_size - 0.9, color = "#1F2937"),
      panel.border = ggplot2::element_rect(color = "#9CA3AF", fill = NA, linewidth = 0.68),
      panel.grid.major = ggplot2::element_line(color = "#E5E7EB", linewidth = 0.35, linetype = "dotted"),
      panel.grid.minor = ggplot2::element_blank(),
      strip.background = ggplot2::element_rect(fill = "#F3F4F6", color = "#D1D5DB", linewidth = 0.5),
      strip.text = ggplot2::element_text(face = "bold", size = base_size - 0.6, color = "#111827"),
      legend.background = ggplot2::element_rect(fill = "white", color = "#D1D5DB", linewidth = 0.4),
      legend.key = ggplot2::element_rect(fill = NA, color = NA),
      legend.title = ggplot2::element_text(face = "bold", size = base_size - 0.7),
      legend.text = ggplot2::element_text(size = base_size - 1.0),
      plot.margin = ggplot2::margin(7, 9, 7, 9, unit = "pt")
    )
}

wrap_clean_label_r <- function(txt_vec, width = 28L) {
  if (exists("wrap_no_orphan_units_r", mode = "function")) return(wrap_no_orphan_units_r(txt_vec, width = width))
  xv <- as.character(txt_vec); if (length(xv) == 0L) return(character(0))
  u <- unique(xv)
  ur <- vapply(u, function(s) {
    if (is.na(s) || !nzchar(trimws(s))) return("")
    paste(strwrap(trimws(s), width = width), collapse = "\n")
  }, character(1), USE.NAMES = FALSE)
  ur[match(xv, u)]
}

add_centroid_repel_labels_gg <- function(p, cent_df, x_col, y_col, label_col, color_col = NULL, size = 3.55, allow_ggrepel = TRUE, obstacle_df = NULL) {
  if (is.null(cent_df) || nrow(cent_df) == 0L) return(p)
  xc <- as.character(x_col)[1L]; yc <- as.character(y_col)[1L]; lc <- as.character(label_col)[1L]
  if (!all(c(xc, yc, lc) %in% names(cent_df))) return(p)
  xv <- suppressWarnings(as.numeric(cent_df[[xc]])); yv <- suppressWarnings(as.numeric(cent_df[[yc]]))
  lv <- as.character(cent_df[[lc]])
  has_col <- !is.null(color_col) && length(color_col) > 0L && nzchar(as.character(color_col)[1L]) && (as.character(color_col)[1L] %in% names(cent_df))
  cv <- if (has_col) as.character(cent_df[[as.character(color_col)[1L]]]) else rep("#111827", nrow(cent_df))
  ok <- is.finite(xv) & is.finite(yv) & !is.na(lv) & nzchar(trimws(lv))
  if (!any(ok)) return(p)
  use_pm <- exists("format_icn_repel_plotmath_vec", mode = "function")
  rlbl_use <- if (use_pm) format_icn_repel_plotmath_vec(lv[ok], bold_all = FALSE) else lv[ok]
  rep_df <- data.frame(rx = xv[ok], ry = yv[ok], rlbl = rlbl_use, rcol = cv[ok], stringsAsFactors = FALSE)
  sz_num <- max(3.25, as.numeric(size)[1L])
  if (isTRUE(allow_ggrepel) && requireNamespace("ggrepel", quietly = TRUE)) {
    rep_with_obs <- rep_df
    if (!is.null(obstacle_df) && is.data.frame(obstacle_df) && nrow(obstacle_df) > 0L && all(c("ox", "oy") %in% names(obstacle_df))) {
      ox <- suppressWarnings(as.numeric(obstacle_df$ox)); oy <- suppressWarnings(as.numeric(obstacle_df$oy))
      ok_o <- is.finite(ox) & is.finite(oy)
      if (any(ok_o)) {
        obs_rows <- data.frame(rx = ox[ok_o], ry = oy[ok_o], rlbl = rep(if (use_pm) "" else "", sum(ok_o)), rcol = rep(rep_df$rcol[1L], sum(ok_o)), stringsAsFactors = FALSE)
        rep_with_obs <- rbind(rep_df, obs_rows)
      }
    }
    rep_fmls <- names(formals(ggrepel::geom_label_repel))
    base_args <- list(
      data = rep_with_obs,
      fill = grDevices::adjustcolor("white", alpha.f = 0.90),
      size = sz_num,
      parse = use_pm,
      show.legend = FALSE,
      inherit.aes = FALSE
    )
    if (!use_pm) base_args$fontface <- if (all(grepl("^[A-Z][a-z.]*[[:space:]]+[a-z]", rep_df$rlbl))) "italic" else "plain"
    if ("seed" %in% rep_fmls) base_args$seed <- 42L
    if ("max.overlaps" %in% rep_fmls) base_args$max.overlaps <- 60
    if ("box.padding" %in% rep_fmls) base_args$box.padding <- 0.30
    if ("point.padding" %in% rep_fmls) base_args$point.padding <- 0.24
    if (has_col) {
      base_args$mapping <- ggplot2::aes(x = .data$rx, y = .data$ry, label = .data$rlbl, color = .data$rcol)
    } else {
      base_args$mapping <- ggplot2::aes(x = .data$rx, y = .data$ry, label = .data$rlbl)
      base_args$color <- "#111827"
    }
    lyr <- tryCatch(do.call(ggrepel::geom_label_repel, base_args), error = function(e) NULL)
    if (!is.null(lyr)) return(p + lyr)
  }
  if (has_col) {
    return(p + ggplot2::geom_label(
      data = rep_df,
      mapping = ggplot2::aes(x = .data$rx, y = .data$ry, label = .data$rlbl, color = .data$rcol),
      fill = grDevices::adjustcolor("white", alpha.f = 0.88),
      size = sz_num, parse = use_pm, show.legend = FALSE, inherit.aes = FALSE
    ))
  }
  p + ggplot2::geom_label(
    data = rep_df,
    mapping = ggplot2::aes(x = .data$rx, y = .data$ry, label = .data$rlbl),
    fill = grDevices::adjustcolor("white", alpha.f = 0.88), color = "#111827",
    size = sz_num, parse = use_pm, show.legend = FALSE, inherit.aes = FALSE
  )
}

empty_packera_panel_gg <- function(
    title = "", msg = "No data available", subtitle = NULL,
    void_theme = FALSE, base_size = 11.4, text_size = 3.85, text_color = "#6B7280"
) {
  p <- ggplot2::ggplot() +
    ggplot2::annotate("text", x = 0.5, y = 0.5, label = msg, size = text_size, color = text_color) +
    ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(0, 1))
  p <- if (isTRUE(void_theme)) {
    p + ggplot2::theme_void()
  } else {
    p + theme_plantmatics_pub(base_size = base_size) +
      ggplot2::theme(axis.text = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(), panel.grid.major = ggplot2::element_blank())
  }
  p + ggplot2::labs(title = title, subtitle = subtitle, x = NULL, y = NULL)
}

theme_packera_open <- function(
    base_size = 10.8, title_delta = 0.5, sub_delta = -1.8,
    sub_lh = 1.14, strip = FALSE, strip_delta = -1.2
) {
  th <- theme_plantmatics_pub(base_size = base_size) + ggplot2::theme(
    panel.border = ggplot2::element_blank(),
    axis.line = ggplot2::element_line(color = "#475569", linewidth = 0.55),
    panel.grid.major = ggplot2::element_line(color = "#E2E8F0", linetype = "dotted", linewidth = 0.45),
    panel.grid.minor = ggplot2::element_blank(),
    plot.title = ggplot2::element_text(face = "bold", size = base_size + title_delta, color = "#0F172A", margin = ggplot2::margin(b = 2)),
    plot.subtitle = ggplot2::element_text(size = base_size + sub_delta, color = "#475569", lineheight = sub_lh, margin = ggplot2::margin(b = 5))
  )
  if (isTRUE(strip)) {
    th <- th + ggplot2::theme(
      strip.background = ggplot2::element_rect(fill = "#F8FAFC", color = NA),
      strip.text = ggplot2::element_text(size = base_size + strip_delta, face = "bold", color = "#0F172A", lineheight = 0.96, margin = ggplot2::margin(3, 3, 3, 3, unit = "pt"))
    )
  }
  th
}

add_packera_centroid_repel <- function(
    p, cent_df, pal_map, is_species = TRUE, x_col = "cx", y_col = "cy",
    grp_col = "group", lbl_col = "lbl", abbr_species = FALSE, sz = 3.00,
    label_size = 0.26, label_pad = 0.14, box_pad = 0.38, point_pad = 0.24, force = 2.8
) {
  if (is.null(cent_df) || nrow(cent_df) < 2L) return(p)
  use_pm <- isTRUE(is_species) && exists("format_icn_repel_plotmath_vec", mode = "function")
  raw_v <- cent_df[[lbl_col]]
  raw_lbl <- if (isTRUE(abbr_species) && isTRUE(is_species) && exists("abbreviate_icn_taxon", mode = "function")) {
    abbreviate_icn_taxon(raw_v, abbreviate_genus = TRUE)
  } else if (isTRUE(abbr_species)) {
    gsub("_", " ", raw_v)
  } else raw_v
  lbl_clean <- if (use_pm) format_icn_repel_plotmath_vec(raw_lbl, bold_all = FALSE) else gsub("_", " ", raw_lbl)
  rep_df <- data.frame(
    rx = cent_df[[x_col]], ry = cent_df[[y_col]], rlbl = lbl_clean,
    rcol = as.character(pal_map[cent_df[[grp_col]]]), stringsAsFactors = FALSE
  )
  rep_df$rcol[is.na(rep_df$rcol)] <- "#475569"
  if (requireNamespace("ggrepel", quietly = TRUE)) {
    return(p + ggrepel::geom_label_repel(
      data = rep_df, mapping = ggplot2::aes(x = .data$rx, y = .data$ry, label = .data$rlbl),
      color = "#0F172A", fill = grDevices::adjustcolor("white", alpha.f = 0.90),
      segment.color = rep_df$rcol, segment.size = 0.45, size = sz, parse = use_pm,
      label.size = label_size, label.padding = grid::unit(label_pad, "lines"),
      box.padding = box_pad, point.padding = point_pad, force = force, max.overlaps = Inf,
      min.segment.length = 0.08, seed = 42L, show.legend = FALSE, inherit.aes = FALSE
    ))
  }
  p
}

.load_env <- environment()
if (!exists(".resolve_self_dir", mode = "function")) {
  .cmn_boot <- c("plantmatics/core/r_bridge/db_r_common_utils.R", file.path(dirname(c(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), unlist(lapply(sys.frames(), function(fr) fr$ofile)))), "..", "..", "core", "r_bridge", "db_r_common_utils.R"))
  .cmn_hit <- .cmn_boot[!is.na(.cmn_boot) & nzchar(.cmn_boot) & file.exists(.cmn_boot)][1L]
  if (!is.na(.cmn_hit)) source(.cmn_hit, local = .load_env)
}
.fig_self_dir <- .resolve_self_dir("plantmatics/figures/shared", "icn_palette_utils.R")
if (!exists(".__PLANTMATICS_THEME_PUB_LOADED__", envir = .load_env, inherits = FALSE) ||
    !exists("get_combinatorial_palette_r", envir = .load_env, mode = "function", inherits = FALSE)) {
  .cmn_r <- normalizePath(file.path(.fig_self_dir, "..", "..", "core", "r_bridge", "db_r_common_utils.R"), mustWork = FALSE)
  if (!exists("is_packera_skip_figures", mode = "function") && file.exists(.cmn_r)) source(.cmn_r, local = .load_env)
  if (file.exists(file.path(.fig_self_dir, "pub_label_math_utils.R"))) source(file.path(.fig_self_dir, "pub_label_math_utils.R"), local = .load_env)
  source(file.path(.fig_self_dir, "icn_palette_utils.R"), local = .load_env)
  if (file.exists(file.path(.fig_self_dir, "taxon_palette_r.R"))) source(file.path(.fig_self_dir, "taxon_palette_r.R"), local = .load_env)
  if (file.exists(file.path(.fig_self_dir, "basemap_canonical_na.R"))) source(file.path(.fig_self_dir, "basemap_canonical_na.R"), local = .load_env)
  source(file.path(.resolve_self_dir("plantmatics/figures/shared", "basemap_exemplar_utils.R"), "basemap_exemplar_utils.R"), local = .load_env)
  source(file.path(.resolve_self_dir("plantmatics/figures/shared", "pub_high_n_plot_utils.R"), "pub_high_n_plot_utils.R"), local = .load_env)
  assign(".__PLANTMATICS_THEME_PUB_LOADED__", TRUE, envir = .load_env)
}
