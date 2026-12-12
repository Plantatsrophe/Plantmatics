if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/figures/morph_plates/step03_figures.R
# Step 03 Canonical 300-DPI PNG Figures (Momocs EFA + LM3 Radial ECT + Ontogeny):
#   1. fig03a_efa_morphospace_and_harmonics.png
#   2. fig03b_topological_ect_and_heteroblasty.png
#   3. fig03c_ontogenetic_heteroblasty_norms.png (via step03c_ontogeny_figures.R)
# ==============================================================================

if (!exists("render_step03a_efa_morphospace_png", mode = "function")) {
  for (.s03a_p in c("plantmatics/figures/morph_plates/step03a_efa_figures.R", file.path(dirname(c(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), unlist(lapply(sys.frames(), function(fr) fr$ofile)))), "step03a_efa_figures.R"))) {
    if (!is.na(.s03a_p) && nzchar(.s03a_p) && file.exists(.s03a_p)) { source(.s03a_p); break }
  }
}
if (!exists("render_step03b_ect_variation_png", mode = "function")) {
  for (.s03b_p in c("plantmatics/figures/morph_plates/step03b_ect_figures.R", file.path(dirname(c(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), unlist(lapply(sys.frames(), function(fr) fr$ofile)))), "step03b_ect_figures.R"))) {
    if (!is.na(.s03b_p) && nzchar(.s03b_p) && file.exists(.s03b_p)) { source(.s03b_p); break }
  }
}
if (!exists("render_step03c_ontogeny_norms_png", mode = "function")) {
  for (.s03c_p in c("plantmatics/figures/morph_plates/step03c_ontogeny_figures.R", file.path(dirname(c(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), unlist(lapply(sys.frames(), function(fr) fr$ofile)))), "step03c_ontogeny_figures.R"))) {
    if (!is.na(.s03c_p) && nzchar(.s03c_p) && file.exists(.s03c_p)) { source(.s03c_p); break }
  }
}

render_step03_figures_suite <- function(
  efa_df,
  specimen_df,
  harm_mat = NULL,
  pca_fit = NULL,
  figures_dir = "outputs/figures",
  output_csv_path = NULL,
  sym_pca_fit = NULL
) {
  if (!requireNamespace("ggplot2", quietly = TRUE) || !requireNamespace("patchwork", quietly = TRUE)) {
    warning("Step 03 figures skipped: ggplot2 and patchwork are required.")
    return(invisible(character(0)))
  }
  fdir <- if (exists("resolve_active_figures_dir", mode = "function")) resolve_active_figures_dir(figures_dir, output_csv_path) else as.character(figures_dir)
  dir.create(fdir, recursive = TRUE, showWarnings = FALSE)

  spec_df <- as.data.frame(if (!is.null(specimen_df) && nrow(specimen_df) > 0L) specimen_df else efa_df, stringsAsFactors = FALSE)
  if (is.null(spec_df) || nrow(spec_df) == 0L) return(invisible(character(0)))

  spec_df$plot_group <- resolve_plot_group_labels(spec_df)
  active_groups <- sort(unique(spec_df$plot_group[!is.na(spec_df$plot_group) & nzchar(spec_df$plot_group) & spec_df$plot_group != "Unknown"]))
  if (length(active_groups) == 0L) active_groups <- unique(spec_df$plot_group)
  spec_df <- spec_df[spec_df$plot_group %in% active_groups, , drop = FALSE]
  bas_m03 <- if ("morph_tier_source" %in% names(spec_df)) is.na(spec_df$morph_tier_source) | !(trimws(as.character(spec_df$morph_tier_source)) %in% c("Cauline_Only_Fallback", "Transitional_Passive")) else rep(TRUE, nrow(spec_df))
  bas_spec_df <- if (any(bas_m03)) spec_df[bas_m03, , drop = FALSE] else spec_df
  bas_efa_df <- if (is.data.frame(efa_df) && "leaf_zone" %in% names(efa_df)) efa_df[is.na(efa_df$leaf_zone) | tolower(trimws(as.character(efa_df$leaf_zone))) == "basal", , drop = FALSE] else efa_df

  pal_map <- get_combinatorial_palette_r(active_groups); shp_map <- get_combinatorial_hollow_shapes_r(active_groups)
  cnt_map <- table(bas_spec_df$plot_group)
  lbl_exprs <- format_icn_label_vec(active_groups, abbreviate_genus = (length(active_groups) > 5L), counts_map = cnt_map)
  names(lbl_exprs) <- active_groups
  bas_spec_df$pc1_num <- if ("PC1" %in% names(bas_spec_df)) suppressWarnings(as.numeric(bas_spec_df$PC1)) else rep(0.0, nrow(bas_spec_df))
  bas_spec_df$pc2_num <- if ("PC2" %in% names(bas_spec_df)) suppressWarnings(as.numeric(bas_spec_df$PC2)) else rep(0.0, nrow(bas_spec_df))

  # Plate 03A: fig03a_efa_morphospace_and_harmonics.png (modular renderer in step03a_efa_figures.R)
  fn_03a <- function() {
    render_step03a_efa_morphospace_png(
      efa_df = efa_df, specimen_df = specimen_df, bas_spec_df = bas_spec_df, bas_efa_df = bas_efa_df,
      pca_fit = pca_fit, sym_pca_fit = sym_pca_fit, fdir = fdir
    )
  }

  # Plate 03B: fig03b_topological_ect_and_heteroblasty.png (modular renderer in step03b_ect_figures.R)
  fn_03b <- function() {
    render_step03b_ect_variation_png(
      efa_df = efa_df, specimen_df = specimen_df, bas_spec_df = bas_spec_df, bas_efa_df = bas_efa_df, fdir = fdir
    )
  }

  fn_03c <- function() {
    if (exists("render_step03c_ontogeny_norms_png", mode = "function")) {
      render_step03c_ontogeny_norms_png(efa_df = efa_df, specimen_df = spec_df, figures_dir = fdir)
    } else ""
  }

  skip_03 <- if (exists("is_packera_skip_figures", mode = "function")) is_packera_skip_figures() else identical(trimws(env_plantmatics_get("PLANTMATICS_SKIP_FIGURES")), "1")
  nw_03 <- if (sink.number() == 0L && !skip_03 && exists("plantmatics_par_lapply", mode = "function") && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(3L, 3L) else 1L
  paths_03 <- if (nw_03 >= 2L) plantmatics_par_lapply(list(fn_03a, fn_03b, fn_03c), function(fn) fn(), mc.cores = min(3L, nw_03)) else list(fn_03a(), fn_03b(), fn_03c())
  invisible(as.character(unlist(paths_03, use.names = FALSE)))
}
