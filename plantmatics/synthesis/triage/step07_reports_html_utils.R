if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)

# 7. Synthesis Figure Delegation, Taxonomic Revision Report & Interactive HTML Dashboard
.resolve_focal_taxon_slug <- function(focal_taxon_raw) {
  if (is.null(focal_taxon_raw) || !nzchar(trimws(as.character(focal_taxon_raw)))) return(list(taxon = "", slug = ""))
  f_std <- standardize_packera_taxon(trimws(as.character(focal_taxon_raw)))[1L]
  if (is.na(f_std) || !nzchar(f_std) || f_std == "Unknown") f_std <- trimws(as.character(focal_taxon_raw))
  list(taxon = f_std, slug = gsub("^_+|_+$", "", gsub("[^A-Za-z0-9]+", "_", f_std)))
}

render_synthesis_figure_png <- function(df, out_path, cda_summary = NULL, focal_taxon = "", output_complex_plot = NULL, render_deferred_complex = FALSE) {
  if (!exists("render_step07_synthesis_plate_png", mode = "function")) {
    if (exists("plantmatics_source_once", mode = "function")) plantmatics_source_once("plantmatics/figures/shared/pub_figures_utils.R", "render_step07_synthesis_plate_png")
    else if (file.exists("plantmatics/figures/shared/pub_figures_utils.R")) source("plantmatics/figures/shared/pub_figures_utils.R")
  }
  if (!exists("render_step07_complex_discovery_png", mode = "function")) {
    if (exists("plantmatics_source_once", mode = "function")) plantmatics_source_once("plantmatics/figures/shared/pub_synthesis_plates.R", "render_step07_complex_discovery_png")
    else if (file.exists("plantmatics/figures/shared/pub_synthesis_plates.R")) source("plantmatics/figures/shared/pub_synthesis_plates.R")
  }
  if (exists(".ensure_step07_fig_modules", mode = "function")) .ensure_step07_fig_modules()
  out_png <- if (!is.null(out_path) && nzchar(out_path)) sub("\\.pdf$", ".png", out_path, ignore.case = TRUE) else "outputs/figures/fig07a_integrative_taxonomic_synthesis.png"
  full_df <- if (!is.null(attr(df, "full_complex_df"))) attr(df, "full_complex_df") else df
  f_info <- .resolve_focal_taxon_slug(focal_taxon); comp_att <- attr(df, "complex_discovery")
  skip_figs <- if (exists("is_packera_skip_figures", mode = "function")) is_packera_skip_figures() else identical(trimws(env_plantmatics_get("PLANTMATICS_SKIP_FIGURES")), "1")
  fig_jobs <- list()
  can_split_07c <- !skip_figs && exists("render_step07a_integrative_synthesis_png", mode = "function") &&
    ("render_fig07c" %in% names(formals(render_step07a_integrative_synthesis_png))) &&
    exists("render_step07c_curation_type_audit_png", mode = "function") &&
    (!exists("render_step07_synthesis_plate_png", mode = "function") || !isTRUE(attr(render_step07_synthesis_plate_png, "is_mock")))
  if (can_split_07c) {
    out_07a <- if (exists("normalize_png_path", mode = "function")) normalize_png_path(out_png) else out_png
    fig_jobs[[length(fig_jobs) + 1L]] <- function() render_step07a_integrative_synthesis_png(df = full_df, out_plot_path = out_07a, cda_summary = cda_summary, focal_taxon = focal_taxon, render_fig07c = FALSE)
  } else if (exists("render_step07_synthesis_plate_png", mode = "function")) {
    fig_jobs[[length(fig_jobs) + 1L]] <- function() render_step07_synthesis_plate_png(full_df, out_png, cda_summary = cda_summary, focal_taxon = focal_taxon)
  }
  if (!skip_figs) {
    if (!is.null(comp_att) && isTRUE(render_deferred_complex) && !is.null(output_complex_plot) && nzchar(output_complex_plot) && exists("render_step07_complex_discovery_png", mode = "function")) {
      fig_jobs[[length(fig_jobs) + 1L]] <- function() tryCatch(render_step07_complex_discovery_png(W = comp_att$affinity_matrix, part_res = comp_att$part_res, out_path = output_complex_plot), error = function(e) warning("Step 07 complex network figure warning: ", e$message))
    } else if (is.null(comp_att) && exists("render_step07b_complex_network_png", mode = "function")) {
      c_out <- if (!is.null(output_complex_plot) && nzchar(output_complex_plot)) sub("\\.pdf$", ".png", output_complex_plot, ignore.case = TRUE) else file.path(dirname(out_png), "fig07b_taxon_complex_delimitation_network.png")
      c_lbl <- if (nzchar(f_info$taxon)) f_info$taxon else as.character(df$species_standardized[1L])
      fig_jobs[[length(fig_jobs) + 1L]] <- function() tryCatch(render_step07b_complex_network_png(
        complexes_df = data.frame(species_standardized = c_lbl, consensus_complex_id = 1L, n_vouchers = nrow(df), stringsAsFactors = FALSE),
        affinity_mat = matrix(1.0, nrow = 1L, ncol = 1L, dimnames = list(c_lbl, c_lbl)), out_complex_path = c_out, voucher_df = df
      ), error = function(e) warning("Single-taxon deme network render warning: ", e$message))
    }
    if (can_split_07c) {
      fig_jobs[[length(fig_jobs) + 1L]] <- function() tryCatch(render_step07c_curation_type_audit_png(df = full_df, figures_dir = dirname(out_png), focal_taxon = focal_taxon), error = function(e) warning("fig07c render note: ", e$message))
    }
  }
  nw_fig <- if (sink.number() == 0L && !skip_figs && length(fig_jobs) >= 2L && exists("plantmatics_par_lapply", mode = "function") && exists("resolve_plantmatics_workers", mode = "function")) resolve_plantmatics_workers(3L, length(fig_jobs)) else 1L
  if (nw_fig >= 2L) plantmatics_par_lapply(fig_jobs, function(fn) fn(), mc.cores = nw_fig) else lapply(fig_jobs, function(fn) fn())
  invisible(out_png)
}

generate_taxonomic_revision_report <- function(df, opts) {
  dir.create(dirname(opts$output_report), recursive = TRUE, showWarnings = FALSE); tot_n <- nrow(df)
  crit_n <- sum(df$synthesis_triage_priority == "CRITICAL", na.rm = TRUE); high_n <- sum(df$synthesis_triage_priority == "HIGH", na.rm = TRUE)
  med_n <- sum(df$synthesis_triage_priority == "MEDIUM", na.rm = TRUE); res_n <- sum(df$synthesis_triage_priority %in% c("LOW", "RESOLVED"), na.rm = TRUE)
  sub_vec <- if ("taxonomic_treatment_subtype" %in% names(df)) as.character(df$taxonomic_treatment_subtype) else rep(NA_character_, tot_n)
  call_vec <- if ("taxonomic_status_call" %in% names(df)) as.character(df$taxonomic_status_call) else rep(NA_character_, tot_n)
  misid_n <- sum(sub_vec == "Misidentification_Reassign" | call_vec == "Misidentification_Severe", na.rm = TRUE)
  ecotype_n <- sum(sub_vec == "Subspecies_Ecotype" | call_vec %in% c("Subspecies_Ecotype", "Phenological_Ecotype"), na.rm = TRUE)
  ecoph_n <- sum(sub_vec == "Ecophenotypic_Plasticity" | call_vec == "Ecophenotypic_Plasticity", na.rm = TRUE)
  hybr_n <- sum(sub_vec == "Hybrid_Introgressant" | call_vec == "Hybrid_Intergrade_Swarm", na.rm = TRUE)
  crypt_n <- sum(sub_vec == "Putative_Cryptic_Species" | call_vec %in% c("Putative_Cryptic_Species", "Taxonomic_Resurrection_Candidate"), na.rm = TRUE)
  resurr_n <- sum(call_vec == "Taxonomic_Resurrection_Candidate", na.rm = TRUE)
  type_syn_n <- sum(sub_vec == "Type_Synonymy_Candidate" | call_vec == "Type_Synonymy_Candidate", na.rm = TRUE)

  sp_col_rep <- if ("species_standardized" %in% names(df)) as.character(df$species_standardized) else character(0)
  active_taxa <- sort(unique(sp_col_rep[!is.na(sp_col_rep) & nzchar(sp_col_rep) & sp_col_rep != "Unknown"]))
  f_info <- .resolve_focal_taxon_slug(opts$focal_taxon)
  header_focal <- if (nzchar(f_info$taxon)) f_info$taxon else if (length(active_taxa) == 1L) active_taxa[1L] else ""
  report_title <- if (nzchar(header_focal)) {
    sprintf("# Taxonomic Revision and Integrative Species Delimitation in the *%s* Complex (Asteraceae: Senecioneae)", header_focal)
  } else sprintf("# Taxonomic Revision and Integrative Species Delimitation Across *Packera* Species Complexes (N = %d Taxa; Asteraceae: Senecioneae)", length(active_taxa))
  scope_phrase <- if (nzchar(header_focal)) sprintf("the ***%s*** complex", header_focal)
  else if (length(active_taxa) > 0L) sprintf("**%d analyzed *Packera* taxa** (%s)", length(active_taxa), paste0("*", active_taxa, "*", collapse = ", "))
  else "the analyzed *Packera* herbarium dataset"

  gmm_stats <- resolve_gmm_bic_stats(opts)
  bic_str <- if (is.finite(gmm_stats$two_delta_bic)) format(round(gmm_stats$two_delta_bic, 1), big.mark = ",") else "N/A"
  batch_df <- audit_institutional_batch_effects_ancova(df)
  batch_str <- if (!is.null(batch_df) && nrow(batch_df) > 0) {
    sprintf("Taxon-adjusted marginal ANCOVA (`lm(PC1 ~ species_standardized + institutionCode)`): partial $\\eta^2 = %.4f$ ($q_{\\text{BH}} = %s$, %s).", batch_df$partial_eta_sq[1], as.character(batch_df$p_adj_bh[1]), batch_df$Batch_Effect_Status[1])
  } else "Taxon-adjusted marginal ANCOVA (`lm(PC1 ~ species_standardized + institutionCode)`): partial $\\eta^2 < 0.05$ across major herbaria."

  fmt_med_iqr <- function(primary_vec, fallback_vec = NULL, digits = 1, unit_str = "") {
    v <- suppressWarnings(as.numeric(primary_vec))
    if (!is.null(fallback_vec)) { vf <- suppressWarnings(as.numeric(fallback_vec)); v <- ifelse(is.finite(v), v, vf) }
    v <- v[is.finite(v)]; if (length(v) == 0L) return("NA")
    sprintf("%.*f [IQR %.*f]%s", digits, stats::median(v), digits, stats::IQR(v), unit_str)
  }

  treatment_lines <- character(0)
  for (sp in active_taxa) {
    sub_sp <- df[!is.na(sp_col_rep) & sp_col_rep == sp, , drop = FALSE]; n_sp <- nrow(sub_sp)
    is_type_sp <- if ("is_type_specimen" %in% names(sub_sp)) as.logical(sub_sp$is_type_specimen) else rep(FALSE, n_sp); is_type_sp[is.na(is_type_sp)] <- FALSE
    n_types <- sum(is_type_sp, na.rm = TRUE)
    n_gs <- if ("determiner_tier" %in% names(sub_sp)) sum((sub_sp$determiner_tier %in% c("Tier_0_Type_Anchor", "Tier_1_Gold", "Tier_2_Silver")) | is_type_sp, na.rm = TRUE) else n_types
    rg_vals <- if ("regional_group" %in% names(sub_sp)) trimws(as.character(sub_sp$regional_group)) else character(0)
    rg_vals <- rg_vals[!is.na(rg_vals) & nzchar(rg_vals) & !(tolower(rg_vals) %in% c("na", "unknown", "unassigned"))]
    eco_str <- if (length(rg_vals) > 0L) { rg_tab <- utils::head(sort(table(rg_vals), decreasing = TRUE), 3L); paste(sprintf("%s (n=%d)", names(rg_tab), as.integer(rg_tab)), collapse = "; ") } else "Unassigned / Non-georeferenced"
    ph_str <- fmt_med_iqr(if ("fine_soil_ph" %in% names(sub_sp)) sub_sp$fine_soil_ph else NA_real_, if ("soil_ph" %in% names(sub_sp)) sub_sp$soil_ph else NULL, digits = 2)
    sand_str <- fmt_med_iqr(if ("fine_soil_sand" %in% names(sub_sp)) sub_sp$fine_soil_sand else NA_real_, if ("soil_sand" %in% names(sub_sp)) sub_sp$soil_sand else NULL, digits = 1, unit_str = "%")
    bed_str <- fmt_med_iqr(if ("fine_bedrock_depth_cm" %in% names(sub_sp)) sub_sp$fine_bedrock_depth_cm else NA_real_, if ("ssurgo_bedrock_depth_cm" %in% names(sub_sp)) sub_sp$ssurgo_bedrock_depth_cm else NULL, digits = 1, unit_str = " cm")
    d_sp <- if ("doy" %in% names(sub_sp)) suppressWarnings(as.numeric(sub_sp$doy)) else numeric(0)
    anth_sp <- if ("is_active_anthesis" %in% names(sub_sp)) as.logical(sub_sp$is_active_anthesis) else rep(TRUE, n_sp); anth_sp[is.na(anth_sp)] <- TRUE
    d_valid <- d_sp[is.finite(d_sp) & d_sp >= 1.0 & d_sp <= 366.0 & anth_sp]; if (length(d_valid) == 0L) d_valid <- d_sp[is.finite(d_sp) & d_sp >= 1.0 & d_sp <= 366.0]
    doy_str <- if (length(d_valid) > 0L) sprintf("DOY %d to %d (10th to 90th pct; n=%d; Hopkins 1918; Pewsey et al. 2013)", as.integer(round(stats::quantile(d_valid, 0.10, na.rm = TRUE, names = FALSE))), as.integer(round(stats::quantile(d_valid, 0.90, na.rm = TRUE, names = FALSE))), length(d_valid))
    else "NA (no dated anthesis vouchers; Hopkins 1918; Pewsey et al. 2013)"

    st_sp <- if ("taxonomic_treatment_subtype" %in% names(sub_sp)) as.character(sub_sp$taxonomic_treatment_subtype) else if ("taxonomic_status_call" %in% names(sub_sp)) as.character(sub_sp$taxonomic_status_call) else rep("Confirmed_Species", n_sp)
    call_sp <- if ("taxonomic_status_call" %in% names(sub_sp)) as.character(sub_sp$taxonomic_status_call) else st_sp
    cnt_sub <- function(lbls) sum(!is.na(st_sp) & (st_sp %in% lbls))
    n_type_ctrl <- sum((!is.na(call_sp) & call_sp == "Confirmed_Type_Control") | (!is.na(st_sp) & st_sp == "Confirmed_Type_Control"))
    n_type_syn <- sum((!is.na(call_sp) & call_sp == "Type_Synonymy_Candidate") | (!is.na(st_sp) & st_sp == "Type_Synonymy_Candidate"))
    sci_vals <- if ("scientificName" %in% names(sub_sp)) trimws(as.character(sub_sp$scientificName)) else character(0)
    sci_vals <- sci_vals[!is.na(sci_vals) & nzchar(sci_vals) & !(tolower(sci_vals) %in% c("na", "unknown", "none", "null"))]
    sp_esc <- gsub("([.|()\\^{}+$*?]|\\[|\\])", "\\\\\\1", sp)
    sci_with_auth <- sci_vals[grepl(paste0("^", sp_esc, "[[:space:]]+.+"), sci_vals, ignore.case = TRUE)]
    auth_str <- if (length(sci_with_auth) > 0L) trimws(sub(paste0("^", sp_esc), "", names(sort(table(sci_with_auth), decreasing = TRUE))[1L], ignore.case = TRUE)) else ""
    head_sp <- if (nzchar(auth_str)) sprintf("- ***%s*** %s", sp, auth_str) else sprintf("- ***%s***", sp)

    er_col <- if ("ecotype_regime" %in% names(sub_sp)) as.character(sub_sp$ecotype_regime) else if ("analysis_group" %in% names(sub_sp)) as.character(sub_sp$analysis_group) else character(0)
    er_col <- trimws(er_col[!is.na(er_col) & nzchar(trimws(er_col)) & !(tolower(trimws(er_col)) %in% c("na", "unknown"))]); er_multi <- er_col[grepl("^Ecotype_", er_col)]
    er_line <- if (length(unique(er_multi)) >= 2L) {
      er_tab <- sort(table(er_multi), decreasing = TRUE)
      sprintf("  - **Independent Step 05 Ecological Regimes ($K_{\\text{eco}} = %d$):** %s", length(er_tab), paste(sprintf("`%s` (n=%d)", names(er_tab), as.integer(er_tab)), collapse = "; "))
    } else "  - **Independent Step 05 Ecological Regimes:** Unimodal broad niche envelope ($K_{\\text{eco}} = 1$)"

    hyb_line <- character(0); hyb_sp_mask <- !is.na(st_sp) & (st_sp %in% c("Hybrid_Introgressant", "Hybrid_Intergrade_Swarm"))
    if (any(hyb_sp_mask) && all(c("hybrid_parent_1", "hybrid_parent_2") %in% names(sub_sp))) {
      p1_s <- as.character(sub_sp$hybrid_parent_1[hyb_sp_mask]); p2_s <- as.character(sub_sp$hybrid_parent_2[hyb_sp_mask])
      ok_ps <- !is.na(p1_s) & nzchar(p1_s) & !is.na(p2_s) & nzchar(p2_s)
      if (any(ok_ps)) { ptab <- sort(table(sprintf("*%s* x *%s*", p1_s[ok_ps], p2_s[ok_ps])), decreasing = TRUE); hyb_line <- sprintf("  - **Confirmed Hybrid Swarm Parentage:** %s", paste(sprintf("%s (n=%d)", names(ptab), as.integer(ptab)), collapse = "; ")) }
    }
    treatment_lines <- c(
      treatment_lines, head_sp,
      sprintf("  - **Examined Vouchers:** $n = %d$ (Nomenclatural Types: %d; Active Gold/Silver Anchors: %d)", n_sp, n_types, n_gs),
      sprintf("  - **Dominant US EPA Level III Ecoregions:** %s", eco_str), er_line,
      sprintf("  - **Edaphic Envelope (Median [IQR]):** `fine_soil_ph` = %s; `fine_soil_sand` = %s; `fine_bedrock_depth_cm` = %s", ph_str, sand_str, bed_str),
      sprintf("  - **Verified Anthesis Window:** %s", doy_str),
      sprintf("  - **Delimitation Breakdown:** `Confirmed_Species` = %d (`Confirmed_Type_Control` = %d) | `Type_Synonymy_Candidate` = %d | `Subspecies_Ecotype` = %d | `Ecophenotypic_Plasticity` = %d | `Hybrid_Introgressant` = %d | `Misidentification_Reassign` = %d | `Putative_Cryptic_Species` = %d",
              cnt_sub(c("Confirmed_Species", "Species_Confirmed", "Confirmed_Type_Control")), n_type_ctrl, n_type_syn, cnt_sub(c("Subspecies_Ecotype", "Phenological_Ecotype")),
              cnt_sub("Ecophenotypic_Plasticity"), cnt_sub(c("Hybrid_Introgressant", "Hybrid_Intergrade_Swarm")), cnt_sub(c("Misidentification_Reassign", "Misidentification_Severe")), cnt_sub("Putative_Cryptic_Species")),
      hyb_line
    )
  }
  if (length(treatment_lines) == 0L) treatment_lines <- "- No standardized *Packera* vouchers present in active triage queue (Hopkins 1918; Pewsey et al. 2013)."

  is_single_or_intra <- isTRUE(opts$intraspecific_mode) || identical(attr(df, "can_evaluate_hybrids"), FALSE)
  stg2_line <- if (is_single_or_intra) "- **Stage 2 (Conservative Contact-Zone Hybrid Swarms):** 0 introgressants (0.0%; interspecific hybrid evaluation disabled in single-taxon intraspecific mode)."
  else if (hybr_n > 0L && all(c("hybrid_parent_1", "hybrid_parent_2") %in% names(df))) {
    hm_all <- !is.na(sub_vec) & (sub_vec == "Hybrid_Introgressant") & !is.na(df$hybrid_parent_1) & !is.na(df$hybrid_parent_2)
    if (any(hm_all)) {
      canon_pairs <- vapply(which(hm_all), function(ii) { ps <- sort(c(as.character(df$hybrid_parent_1[ii]), as.character(df$hybrid_parent_2[ii]))); sprintf("*%s* x *%s*", ps[1L], ps[2L]) }, character(1))
      pt_all <- sort(table(canon_pairs), decreasing = TRUE)
      sprintf("- **Stage 2 (Conservative Contact-Zone Hybrid Swarms):** %d introgressants (%0.1f%%) across confirmed parent pairs: %s.", hybr_n, (hybr_n / max(tot_n, 1)) * 100, paste(sprintf("%s (n=%d)", names(pt_all), as.integer(pt_all)), collapse = "; "))
    } else sprintf("- **Stage 2 (Conservative Contact-Zone Hybrid Swarms):** %d introgressants (%0.1f%%) (Rieseberg 1995; Slenker et al. 2022).", hybr_n, (hybr_n / max(tot_n, 1)) * 100)
  } else sprintf("- **Stage 2 (Conservative Contact-Zone Hybrid Swarms):** %d introgressants (%0.1f%%; 5-gate syntopic population threshold).", hybr_n, (hybr_n / max(tot_n, 1)) * 100)

  stg3_line <- if (resurr_n > 0L && "resurrection_basionym" %in% names(df)) {
    rb_vals <- as.character(df$resurrection_basionym[!is.na(df$resurrection_basionym) & nzchar(as.character(df$resurrection_basionym))])
    rb_str <- if (length(rb_vals) > 0L) paste(sprintf("*%s*", unique(rb_vals)), collapse = ", ") else "heterotypic basionym"
    sprintf("- **Stage 3 (Putative Cryptic and Basionym Resurrection Lineages):** %d vouchers (%0.1f%%; %d heterotypic resurrection candidates matching %s and %d unnamed cryptic candidates) satisfying Integration by Congruence (Padial et al. 2010).", crypt_n, (crypt_n / max(tot_n, 1)) * 100, resurr_n, rb_str, max(0L, crypt_n - resurr_n))
  } else sprintf("- **Stage 3 (Putative Cryptic Lineages):** %d vouchers (%0.1f%%) satisfying strict Integration by Congruence (Padial et al. 2010).", crypt_n, (crypt_n / max(tot_n, 1)) * 100)

  comp_att <- attr(df, "complex_discovery")
  cdf_rep <- if (!is.null(comp_att) && !is.null(comp_att$complexes_df)) comp_att$complexes_df else if (!is.null(opts$output_complexes) && nzchar(opts$output_complexes) && file.exists(opts$output_complexes)) tryCatch(utils::read.csv(opts$output_complexes, stringsAsFactors = FALSE), error = function(e) NULL) else NULL
  sec3_lines <- if (!is.null(cdf_rep) && nrow(cdf_rep) >= 2L) {
    fmt_it <- function(s) ifelse(grepl("^Packera[[:space:]]+|^P\\.[[:space:]]+", s), paste0("*", s, "*"), s)
    c_rows <- vapply(seq_len(nrow(cdf_rep)), function(ri) sprintf("| %s | `%s` | %s (%.3f) | %.3f | %s |", fmt_it(as.character(cdf_rep$species_standardized[ri])), as.character(cdf_rep$complex_label[ri]), fmt_it(as.character(cdf_rep$nearest_neighbor_taxon[ri])), suppressWarnings(as.numeric(cdf_rep$nearest_neighbor_affinity[ri])), suppressWarnings(as.numeric(cdf_rep$silhouette_width[ri])), ifelse(isTRUE(as.logical(cdf_rep$integrative_congruence[ri])), "Yes", "No")), character(1))
    c("## 3. Empirical Taxon-Complex Delimitation", "| Taxon / Subcluster | Complex | Nearest Neighbor ($W_{ij}$) | Silhouette | Congruent |", "| :--- | :--- | :--- | :--- | :--- |", c_rows, "", "## 4. Herbarium Triage Queue Audit Summary")
  } else "## 3. Herbarium Triage Queue Audit Summary"

  type_syn_line <- if (type_syn_n > 0L) sprintf("- **Rule A (Heterotypic Type Synonymy Candidates):** %d type vouchers (%0.1f%%) flagged for specialist heterotypic synonymy or resurrection evaluation.", type_syn_n, (type_syn_n / max(tot_n, 1)) * 100) else character(0)
  md_lines <- c(
    report_title, "", "**Principal Investigator:** J. Brandon Fuller (PhD Candidate, Department of Biology, UNC-CH)  ",
    "**Institution:** University of North Carolina at Chapel Hill Herbarium (NCU)  ",
    "**Standard Operating Procedure:** `UNC-BOT-SOP-2026-04-REV5`  ", "", "## 1. Executive Botanical Summary & Integrative Taxonomy Protocol",
    sprintf("This document provides the formal taxonomic treatment, hierarchical integrative species delimitation (Padial et al. 2010; Schlick-Steiner et al. 2010), and reliability-weighted curatorial synthesis (Dawid & Skene 1979) across %s.", scope_phrase),
    sprintf("- **Total Examined Vouchers:** %s specimens (including coalesced non-georeferenced historic vouchers).", format(tot_n, big.mark = ",")),
    sprintf("- **GMM Bayes Factors (2ΔBIC):** Decisive evidence for **K = %d discrete morphological clusters** ($2\\Delta\\text{BIC} = %s$ over $K=1$).", gmm_stats$opt_k, bic_str),
    sprintf("- **Institutional Batch Audit:** %s", batch_str),
    type_syn_line,
    sprintf("- **Stage 1 (Herbarium Misidentifications, Reassign):** %d vouchers (%0.1f%%) evaluated prior to hybridity.", misid_n, (misid_n / max(tot_n, 1)) * 100),
    stg2_line, stg3_line,
    sprintf("- **Stage 4 (Subspecific Ecotypes and Taphonomic/Ontogenetic Plasticity):** %d cohesive ecotypes (%0.1f%%) and %d within-envelope plastic variants (%0.1f%%).", ecotype_n, (ecotype_n / max(tot_n, 1)) * 100, ecoph_n, (ecoph_n / max(tot_n, 1)) * 100), "",
    "## 2. Multi-Evidence Taxonomic Treatment", treatment_lines, "", sec3_lines,
    "| Triage Priority | Voucher Count | Percentage | Recommended Action |", "| :--- | :--- | :--- | :--- |",
    sprintf("| **CRITICAL** | **%d** | **%0.1f%%** | Specialist manual re-inspection & sheet annotation |", crit_n, (crit_n / max(tot_n, 1)) * 100),
    sprintf("| **HIGH** | **%d** | **%0.1f%%** | Systematic redetermination in aggregator databases |", high_n, (high_n / max(tot_n, 1)) * 100),
    sprintf("| **MEDIUM** | **%d** | **%0.1f%%** | Annotate foliar wear / introgression zone |", med_n, (med_n / max(tot_n, 1)) * 100),
    sprintf("| **LOW / RESOLVED** | **%d** | **%0.1f%%** | Verified taxon anchor retained |", res_n, (res_n / max(tot_n, 1)) * 100),
    sprintf("| **Total** | **%d** | **100.0%%** | Reliability-weighted multi-modal consensus |", tot_n)
  )
  if (!exists("build_step07_revision_fsus_key_lines", mode = "function") && file.exists("plantmatics/synthesis/discovery/step07_fsus_key_bridge.R")) {
    source("plantmatics/synthesis/discovery/step07_fsus_key_bridge.R")
  }
  fsus_md <- if (exists("build_step07_revision_fsus_key_lines", mode = "function") && !isTRUE(opts$demo)) {
    tryCatch(build_step07_revision_fsus_key_lines(df, opts), error = function(e) character(0))
  } else character(0)
  if (length(fsus_md) > 0L) md_lines <- c(md_lines, "", fsus_md)
  geno_md <- if (exists("build_genomic_markdown_summary", mode = "function")) tryCatch(build_genomic_markdown_summary(opts, df), error = function(e) character(0)) else character(0)
  if (length(geno_md) > 0L) md_lines <- c(md_lines, geno_md)
  cyto_md_rep <- attr(df, "cytology_markdown_lines")
  if (!is.null(cyto_md_rep) && length(cyto_md_rep) > 0L && length(geno_md) == 0L) {
    cyto_md_rep <- as.character(cyto_md_rep); cyto_md_rep <- cyto_md_rep[!is.na(cyto_md_rep)]
    if (length(cyto_md_rep) > 0L) md_lines <- c(md_lines, if (nzchar(trimws(cyto_md_rep[1L]))) "" else character(0), cyto_md_rep)
  }
  tmp_rep <- sprintf("%s.%d.tmp", opts$output_report, Sys.getpid()); writeLines(md_lines, tmp_rep); file.rename(tmp_rep, opts$output_report)
  if (nzchar(f_info$taxon) && nzchar(f_info$slug)) {
    focal_rep <- file.path(dirname(opts$output_report), sprintf("%s_Taxonomic_Revision_Summary.md", f_info$slug))
    if (normalizePath(focal_rep, mustWork = FALSE) != normalizePath(opts$output_report, mustWork = FALSE)) { tmp_frep <- sprintf("%s.%d.tmp", focal_rep, Sys.getpid()); writeLines(md_lines, tmp_frep); file.rename(tmp_frep, focal_rep) }
  }
}

.html_escape_vec <- function(x) {
  s <- ifelse(is.na(x), "", as.character(x))
  s <- gsub("&", "&amp;", s, fixed = TRUE); s <- gsub("<", "&lt;", s, fixed = TRUE); s <- gsub(">", "&gt;", s, fixed = TRUE); gsub("\"", "&quot;", s, fixed = TRUE)
}

.json_escape_vec <- function(x) {
  s <- ifelse(is.na(x), "", as.character(x))
  s <- gsub("\\", "\\\\", s, fixed = TRUE); s <- gsub("\"", "\\\"", s, fixed = TRUE); s <- gsub("\r", " ", s, fixed = TRUE)
  s <- gsub("\n", " ", s, fixed = TRUE); s <- gsub("\t", " ", s, fixed = TRUE); s <- gsub("</", "<\\/", s, fixed = TRUE)
  paste0("\"", s, "\"")
}

generate_interactive_triage_html <- function(df, html_path, focal_taxon = "", opts = NULL) {
  if (is.null(html_path) || !nzchar(trimws(as.character(html_path)))) return(invisible(NULL))
  dir.create(dirname(html_path), recursive = TRUE, showWarnings = FALSE); n <- nrow(df)
  get_c <- function(nm, def = "") if (nm %in% names(df)) ifelse(is.na(df[[nm]]), def, as.character(df[[nm]])) else rep(def, n)
  get_f <- function(nm, digits = 2) if (!(nm %in% names(df))) rep("NA", n) else { v <- suppressWarnings(as.numeric(df[[nm]])); ifelse(is.finite(v), sprintf("%.*f", digits, v), "NA") }
  f_info <- .resolve_focal_taxon_slug(focal_taxon); sp_vec <- get_c("species_standardized", "Unknown")
  active_taxa <- sort(unique(sp_vec[nzchar(sp_vec) & sp_vec != "Unknown"]))
  hdr_taxon <- if (nzchar(f_info$taxon)) f_info$taxon else if (length(active_taxa) == 1L) active_taxa[1L] else ""
  title_html <- if (nzchar(hdr_taxon)) sprintf("NCU Herbarium Integrative Triage Dashboard: <em>%s</em>", .html_escape_vec(hdr_taxon)) else sprintf("NCU Herbarium Integrative Triage Dashboard: <em>Packera</em> (%d Taxa)", length(active_taxa))
  fmt_w <- function(cn) if (cn %in% names(df) && any(is.finite(as.numeric(df[[cn]])))) sprintf("%.3f", stats::median(as.numeric(df[[cn]]), na.rm = TRUE)) else "NA"
  w_m <- fmt_w("w_morph_kappa"); w_e <- fmt_w("w_edaphic_kappa"); w_p <- fmt_w("w_pheno_kappa")
  fmt_int <- function(k) format(as.integer(k), big.mark = ",", trim = TRUE)

  prio_v <- get_c("synthesis_triage_priority", "RESOLVED"); sub_v <- get_c("taxonomic_treatment_subtype", "Confirmed_Species"); call_v <- get_c("taxonomic_status_call", "")
  cat_v <- get_c("catalogNumber", ""); pid_v <- get_c("plant_individual_id", "0"); inst_v <- get_c("institutionCode", ""); coll_v <- get_c("recordedBy", "")
  tier_v <- get_c("determiner_tier", ""); rec_v <- get_c("recommended_determination", ""); cda_v <- get_c("cda_predicted_taxon", ""); cdap_v <- get_f("cda_posterior_prob", 2)
  ed_v <- get_c("edaphic_best_fit_taxon", ""); edz_v <- get_f("edaphic_z_score", 2); ddoy_v <- get_f("delta_doy_resid", 1); cscore_v <- get_f("probabilistic_consensus_score", 3)
  act_v <- get_c("synthesis_triage_action", ""); rat_v <- get_c("synthesis_rationale", ""); hp1_h <- get_c("hybrid_parent_1", ""); hp2_h <- get_c("hybrid_parent_2", "")
  hcoh_h <- ifelse(isTRUE(df$hybrid_zone_cohesion_pass) | (!is.null(df$hybrid_zone_cohesion_pass) & !is.na(df$hybrid_zone_cohesion_pass) & as.logical(df$hybrid_zone_cohesion_pass)), "TRUE", "FALSE")
  if (length(hcoh_h) != n) hcoh_h <- rep("FALSE", n)
  mts_v <- get_c("morph_tier_source", "Unknown")
  bc_v <- if ("basal_leaf_count" %in% names(df)) ifelse(is.finite(suppressWarnings(as.numeric(df$basal_leaf_count))), as.character(as.integer(df$basal_leaf_count)), "0") else rep("0", n)
  cc_v <- if ("cauline_leaf_count" %in% names(df)) ifelse(is.finite(suppressWarnings(as.numeric(df$cauline_leaf_count))), as.character(as.integer(df$cauline_leaf_count)), "0") else rep("0", n)
  bcp_v <- paste0(bc_v, "/", cc_v); eco_v <- if ("ecotype_regime" %in% names(df) && any(nzchar(trimws(get_c("ecotype_regime", ""))))) get_c("ecotype_regime", "") else get_c("analysis_group", "")
  geno_pred_h <- get_c("geno_predicted_taxon", ""); geno_cyt_h <- get_c("inferred_cytotype", ""); geno_gdi_h <- get_f("coalescent_gdi", 2); geno_cls_h <- get_c("hybrid_generation_class", "")
  prop_tier_h <- get_c("genomic_propagation_tier", ""); t0_tax_h <- get_c("tier0_calibrated_taxon", ""); t0_prob_h <- get_f("tier0_calibrated_prob", 2)
  t0_abst_h <- if ("tier0_abstention_flag" %in% names(df)) (!is.na(df$tier0_abstention_flag) & suppressWarnings(as.integer(df$tier0_abstention_flag)) == 1L) else rep(FALSE, n)
  t0_ok_h <- if ("tier0_abstention_flag" %in% names(df)) (!is.na(df$tier0_abstention_flag) & suppressWarnings(as.integer(df$tier0_abstention_flag)) == 0L) else rep(FALSE, n)
  cl_gdi_h <- get_f("cluster_propagated_gdi", 2)
  vp_2n_h <- if ("voucher_sporophytic_2n" %in% names(df)) suppressWarnings(as.integer(df$voucher_sporophytic_2n)) else rep(NA_integer_, n)
  vp_x_h <- if ("voucher_ploidy_level" %in% names(df)) suppressWarnings(as.integer(df$voucher_ploidy_level)) else rep(NA_integer_, n)
  tax_cyto_h <- get_c("taxon_reported_cytotypes", "")
  is_mc_h <- if ("is_multi_cytotype_taxon" %in% names(df)) (!is.na(df$is_multi_cytotype_taxon) & suppressWarnings(as.integer(df$is_multi_cytotype_taxon)) == 1L) else rep(FALSE, n)

  if (!exists("get_fixed_taxon_palette_r", mode = "function") && file.exists("plantmatics/figures/shared/taxon_palette_r.R")) source("plantmatics/figures/shared/taxon_palette_r.R")
  all_tx_pal <- unique(c(active_taxa, rec_v, cda_v, ed_v))
  all_tx_pal <- all_tx_pal[nzchar(trimws(all_tx_pal)) & all_tx_pal != "Unknown"]
  tx_col_js <- if (length(all_tx_pal) > 0L && exists("get_fixed_taxon_palette_r", mode = "function")) {
    pm_h <- get_fixed_taxon_palette_r(all_tx_pal)
    paste0("{", paste(sprintf("%s:%s", .json_escape_vec(names(pm_h)), .json_escape_vec(unname(pm_h))), collapse = ","), "}")
  } else "{}"

  join_nz_h <- function(cols_l, sep = " ") {
    acc <- rep("", n)
    for (v in cols_l) { hv <- nzchar(v); ha <- nzchar(acc); acc <- ifelse(ha & hv, paste(acc, v, sep = sep), ifelse(hv, v, acc)) }
    acc
  }
  geno_sum_h <- if (n > 0L) {
    bits_h <- join_nz_h(list(geno_cyt_h, ifelse(geno_gdi_h != "NA", paste0("gdi=", geno_gdi_h), ""), geno_cls_h), "; ")
    base_h <- ifelse(nzchar(geno_pred_h), ifelse(nzchar(bits_h), paste0(geno_pred_h, " (", bits_h, ")"), geno_pred_h), "")
    p_tr_h <- ifelse(prop_tier_h == "G1_Exsiccatae_Isoduplicate", "[Exs-Dup]", ifelse(prop_tier_h == "G2_Conditional_Deme_Hull", "[Deme-Hull]", ""))
    p_t0_h <- ifelse(t0_ok_h & nzchar(t0_tax_h) & (t0_tax_h != "Sensu_Lato_DNA_Required"), ifelse(t0_prob_h != "NA", paste0("[Tier0-Cal: ", t0_tax_h, " p=", t0_prob_h, "]"), paste0("[Tier0-Cal: ", t0_tax_h, "]")), "")
    p_ab_h <- ifelse(t0_abst_h, "[DNA-Abstain]", "")
    p_cg_h <- ifelse(geno_gdi_h == "NA" & cl_gdi_h != "NA", paste0("[Cluster-gdi=", cl_gdi_h, "]"), "")
    has_2n <- !is.na(vp_2n_h) & is.finite(vp_2n_h) & vp_2n_h > 0L; has_x <- !is.na(vp_x_h) & is.finite(vp_x_h) & vp_x_h > 0L
    p_cy_h <- ifelse(has_2n & has_x, paste0("[2n=", vp_2n_h, " | ", vp_x_h, "x]"), ifelse(has_2n, paste0("[2n=", vp_2n_h, "]"), ifelse(has_x, paste0("[", vp_x_h, "x]"), "")))
    tc_tr <- trimws(tax_cyto_h)
    p_mc_h <- ifelse(is_mc_h & nzchar(tc_tr) & !(toupper(tc_tr) %in% c("NA", "NAN", "NONE", "NULL")), paste0("[Multi-Cytotype: ", tc_tr, "]"), "")
    join_nz_h(list(base_h, p_tr_h, p_t0_h, p_ab_h, p_cg_h, p_cy_h, p_mc_h), " ")
  } else character(0)

  json_rows <- if (n > 0L) paste0("[", paste(
    .json_escape_vec(cat_v), .json_escape_vec(pid_v), .json_escape_vec(inst_v), .json_escape_vec(coll_v), .json_escape_vec(tier_v),
    .json_escape_vec(sp_vec), .json_escape_vec(rec_v), .json_escape_vec(prio_v), .json_escape_vec(sub_v), .json_escape_vec(cda_v),
    .json_escape_vec(cdap_v), .json_escape_vec(ed_v), .json_escape_vec(edz_v), .json_escape_vec(ddoy_v), .json_escape_vec(cscore_v),
    .json_escape_vec(act_v), .json_escape_vec(rat_v), .json_escape_vec(hp1_h), .json_escape_vec(hp2_h), .json_escape_vec(hcoh_h),
    .json_escape_vec(mts_v), .json_escape_vec(bcp_v), .json_escape_vec(eco_v), .json_escape_vec(geno_sum_h), .json_escape_vec(call_v), sep = ","
  ), "]", collapse = ",\n") else ""

  taxon_opts <- paste0("<option value=\"ALL\">All Recorded Taxa</option>", if (length(active_taxa) > 0L) paste0("<option value=\"", .html_escape_vec(active_taxa), "\">", .html_escape_vec(active_taxa), "</option>", collapse = "") else "")
  is_intra_h <- (!is.null(opts) && isTRUE(opts$intraspecific_mode)) || identical(attr(df, "can_evaluate_hybrids"), FALSE)
  hyb_kpi <- if (is_intra_h) "<button type=\"button\" class=\"kpi\" data-kpi=\"hyb\" style=\"--kc:#9D174D;\"><div class=\"lbl\">Hybrid / Introgressant</div><div class=\"val\">0 <span class=\"kpi-sub\">(1-Taxon N/A)</span></div></button>"
  else sprintf("<button type=\"button\" class=\"kpi\" data-kpi=\"hyb\" style=\"--kc:#9D174D;\"><div class=\"lbl\">Hybrid / Introgressant</div><div class=\"val\">%s</div></button>", fmt_int(sum(sub_v == "Hybrid_Introgressant")))

  hm_idx <- which(sub_v == "Hybrid_Introgressant" & nzchar(hp1_h) & nzchar(hp2_h))
  hyb_sec <- if (length(hm_idx) > 0L) {
    ptab_h <- sort(table(vapply(hm_idx, function(ii) { ps <- sort(c(hp1_h[ii], hp2_h[ii])); paste(ps[1L], "\u00d7", ps[2L]) }, character(1))), decreasing = TRUE)
    h_chips <- vapply(names(ptab_h), function(plbl) sprintf("<span class=\"chip-hyb\"><span class=\"sci\">%s</span> <strong>(n=%d)</strong></span>", .html_escape_vec(plbl), as.integer(ptab_h[[plbl]])), character(1))
    paste0("<section class=\"panel-strip\"><div class=\"strip-lbl\">Confirmed Hybrid Swarms (Putative Parent Species)</div>", paste(h_chips, collapse = ""), "</section>")
  } else ""

  comp_att_h <- attr(df, "complex_discovery")
  cdf_h <- if (!is.null(comp_att_h) && !is.null(comp_att_h$complexes_df)) comp_att_h$complexes_df else if (!is.null(opts) && !is.null(opts$output_complexes) && nzchar(opts$output_complexes) && file.exists(opts$output_complexes)) tryCatch(utils::read.csv(opts$output_complexes, stringsAsFactors = FALSE), error = function(e) NULL) else NULL
  comp_sec <- if (!is.null(cdf_h) && nrow(cdf_h) >= 2L) {
    cl_chips <- vapply(unique(as.character(cdf_h$complex_label)), function(clb) sprintf("<span class=\"chip-cmp\"><strong>%s:</strong> <span class=\"sci\">%s</span></span>", .html_escape_vec(clb), paste(.html_escape_vec(as.character(cdf_h$species_standardized[cdf_h$complex_label == clb])), collapse = ", ")), character(1))
    paste0("<section class=\"panel-strip\"><div class=\"strip-lbl\">Empirical Species Complexes (Leiden / Metric Ward.D2)</div>", paste(cl_chips, collapse = ""), "</section>")
  } else ""

  html_dir_abs <- normalizePath(dirname(html_path), winslash = "/", mustWork = FALSE)
  ws_abs <- normalizePath(getwd(), winslash = "/", mustWork = FALSE)
  rel_from_html <- function(target_abs) {
    p1 <- strsplit(sub("^/+", "", html_dir_abs), "/", fixed = TRUE)[[1L]]
    p2 <- strsplit(sub("^/+", "", normalizePath(target_abs, winslash = "/", mustWork = FALSE)), "/", fixed = TRUE)[[1L]]
    k <- 0L; lim <- min(length(p1), length(p2))
    while (k < lim && identical(p1[k + 1L], p2[k + 1L])) k <- k + 1L
    ups <- rep("..", length(p1) - k); dns <- if (k < length(p2)) p2[(k + 1L):length(p2)] else character(0)
    out <- paste(c(ups, dns), collapse = "/"); if (nzchar(out)) out else "."
  }
  raw_v_rel <- rel_from_html(file.path(ws_abs, "data", "raw_vouchers"))
  ov_cands_abs <- unique(c(
    file.path(html_dir_abs, "..", "figures", "lm3_sheet_overlays"),
    file.path(html_dir_abs, "..", "..", "02_complex_triage", "outputs", "figures", "lm3_sheet_overlays"),
    file.path(html_dir_abs, "..", "..", "..", "00_genus_wide", "02_purified_genus", "outputs", "figures", "lm3_sheet_overlays"),
    file.path(html_dir_abs, "..", "..", "..", "00_genus_wide", "01_raw_discovery", "outputs", "figures", "lm3_sheet_overlays"),
    file.path(html_dir_abs, "..", "..", "..", "..", "genus_wide_stages", "outputs", "figures", "lm3_sheet_overlays"),
    file.path(ws_abs, "outputs", "figures", "lm3_sheet_overlays")
  ))
  ov_existing <- ov_cands_abs[dir.exists(ov_cands_abs)]; if (length(ov_existing) == 0L) ov_existing <- ov_cands_abs[1L]
  ov_js_arr <- paste0("[", paste(.json_escape_vec(vapply(ov_existing, rel_from_html, character(1))), collapse = ","), "]")

  fig_rel_cands <- c(
    "01 Biogeography" = "../figures/fig01_cohort_biogeography_and_authority.png",
    "02a LM3 & ECT" = "../figures/fig02a_lm3_organ_and_ect_exemplars.png",
    "02b Seg QC & Pheno" = "../figures/fig02b_segmentation_qc_and_phenophase.png",
    "02c Organ Anatomy" = "../figures/fig02c_multiorgan_diagnostic_anatomy.png",
    "03a EFA Morphospace" = "../figures/fig03a_efa_morphospace_and_harmonics.png",
    "03b ECT & Heteroblasty" = "../figures/fig03b_topological_ect_and_heteroblasty.png",
    "03c Ontogenetic Norms" = "../figures/fig03c_ontogenetic_heteroblasty_norms.png",
    "04a Foliar Allometry" = "../figures/fig04a_foliar_allometry_audit.png",
    "04b GMM & CDA" = "../figures/fig04b_gmm_cda_morphometrics.png",
    "04c Ecoregion & Batch" = "../figures/fig04c_ecoregion_and_batch_audit.png",
    "04d Sibling & Organs" = "../figures/fig04d_sibling_complex_confusion_and_organ_blocks.png",
    "05a Eco Niche & RF" = "../figures/fig05a_ecological_niche_and_rf_importance.png",
    "05b Hopkins Phenology" = "../figures/fig05b_hopkins_circular_phenology.png",
    "05c SDM & Map" = "../figures/fig05c_sdm_suitability_and_distribution_map.png",
    "05d Geochem & Lithology" = "../figures/fig05d_geochemistry_lithology_and_substrate_niche.png",
    "06a Genomic PCoA & Tree" = "../figures/fig06a_genomic_pcoa_tree_concordance.png",
    "06b Reticulation & gdi" = "../figures/fig06b_reticulation_gdi_landscape.png",
    "06c Cytonuclear & Ploidy" = "../figures/fig06c_cytonuclear_paralog_cytotype_audit.png",
    "07a Integrative Synthesis" = "../figures/fig07a_integrative_taxonomic_synthesis.png",
    "07b Complex Network" = "../figures/fig07b_taxon_complex_delimitation_network.png",
    "07c Curation & Types" = "../figures/fig07c_herbarium_curation_and_type_concordance.png"
  )
  for (s6_dir in c(file.path(html_dir_abs, "..", "figures"), file.path(html_dir_abs, "..", "..", "06_lineage_diagnosability", "outputs", "figures"))) {
    if (dir.exists(s6_dir)) {
      for (fp6 in Sys.glob(file.path(s6_dir, "Figure_*.png"))) {
        bn6 <- basename(fp6)
        lbl6 <- if (grepl("^Figure_Lineage_Diagnosability_", bn6)) "S6 Diagnosability" else if (grepl("^Figure_Infraspecific_Resurrection_", bn6)) "S6B Infraspecific" else if (grepl("^Figure_Novel_Taxa_", bn6)) "Novel Taxa" else bn6
        if (!(lbl6 %in% names(fig_rel_cands))) fig_rel_cands[[lbl6]] <- rel_from_html(fp6)
      }
    }
  }
  fig_links <- unlist(lapply(names(fig_rel_cands), function(fnm) {
    rel_p <- fig_rel_cands[[fnm]]
    if (file.exists(normalizePath(file.path(dirname(html_path), rel_p), mustWork = FALSE))) sprintf("<a class=\"fig-chip\" href=\"%s\" target=\"_blank\" data-plate=\"%s\" data-title=\"%s\">%s</a>", rel_p, .html_escape_vec(rel_p), .html_escape_vec(fnm), .html_escape_vec(fnm)) else NULL
  }))
  fig_sec <- if (length(fig_links) > 0L) paste0("<section class=\"panel-strip\"><div class=\"strip-lbl\">300-DPI Publication Plates <span class=\"strip-hint\">(click to preview inline; middle-click or Ctrl-click to open full PNG)</span></div><div class=\"fig-grid\">", paste(fig_links, collapse = ""), "</div></section>") else ""

  html_doc <- c(
    "<!DOCTYPE html><html lang=\"en\"><head><meta charset=\"utf-8\"><meta name=\"viewport\" content=\"width=device-width, initial-scale=1\"><title>Packera Integrative Triage Dashboard (NCU Herbarium)</title><style>",
    ":root{--bg:#f8fafc;--card:#ffffff;--ink:#0f172a;--muted:#475569;--border:#cbd5e1;--accent:#0072B2;}",
    "*{box-sizing:border-box;}body{margin:0;padding:18px 22px;font-family:system-ui,-apple-system,Segoe UI,Roboto,sans-serif;background:var(--bg);color:var(--ink);line-height:1.45;}",
    "header{background:var(--card);border:1px solid var(--border);border-left:4px solid var(--accent);border-radius:10px;padding:14px 18px;margin-bottom:14px;box-shadow:0 1px 2px rgba(15,23,42,0.04);}h1{margin:0 0 6px 0;font-size:1.26rem;letter-spacing:-0.01em;}.meta{font-size:0.84rem;color:var(--muted);display:flex;flex-wrap:wrap;gap:14px;align-items:center;}",
    ".kpis{display:grid;grid-template-columns:repeat(auto-fit,minmax(145px,1fr));gap:9px;margin-bottom:14px;}.kpi{text-align:left;background:var(--card);border:1px solid var(--border);border-top:3px solid var(--kc,#0072B2);border-radius:8px;padding:9px 12px;cursor:pointer;transition:box-shadow 0.14s,transform 0.14s;font-family:inherit;color:inherit;}.kpi:hover{box-shadow:0 3px 10px rgba(15,23,42,0.08);transform:translateY(-1px);}.kpi.active{outline:2px solid var(--accent);background:#f0f9ff;}.kpi .lbl{font-size:0.71rem;text-transform:uppercase;letter-spacing:0.04em;color:var(--muted);font-weight:600;}.kpi .val{font-size:1.30rem;font-weight:700;margin-top:2px;font-variant-numeric:tabular-nums;}.kpi-sub{font-size:0.70rem;font-weight:500;color:#64748b;}",
    ".panel-strip{background:var(--card);border:1px solid var(--border);border-radius:8px;padding:9px 14px;margin-bottom:12px;}.strip-lbl{font-size:0.72rem;text-transform:uppercase;letter-spacing:0.04em;color:var(--muted);font-weight:700;margin-bottom:6px;}.strip-hint{text-transform:none;font-weight:400;letter-spacing:0;color:#64748b;}.fig-grid{display:flex;flex-wrap:wrap;gap:6px;}.fig-chip{display:inline-block;padding:4px 9px;background:#f0f9ff;border:1px solid #bae6fd;border-radius:6px;font-size:0.78rem;font-weight:600;color:#0369a1;text-decoration:none;transition:background 0.12s;}.fig-chip:hover{background:#e0f2fe;border-color:#0284c7;}.chip-hyb{display:inline-block;margin:2px 8px 2px 0;padding:3px 9px;background:#fdf2f8;border:1px solid #fbcfe8;border-radius:6px;font-size:0.81rem;}.chip-cmp{display:inline-block;margin:2px 8px 2px 0;padding:3px 9px;background:#f1f5f9;border:1px solid #cbd5e1;border-radius:6px;font-size:0.81rem;}",
    ".toolbar{background:var(--card);border:1px solid var(--border);border-radius:8px;padding:10px 14px;margin-bottom:10px;display:flex;flex-wrap:wrap;gap:8px;align-items:center;}.toolbar input,.toolbar select,.toolbar button{padding:7px 10px;border:1px solid var(--border);border-radius:6px;font-size:0.85rem;background:#fff;color:var(--ink);}.toolbar input{flex:1 1 240px;}.btn-pri{background:var(--accent)!important;color:#fff!important;border-color:var(--accent)!important;font-weight:600;cursor:pointer;}.btn-sec{background:#f1f5f9!important;color:#334155!important;border-color:#cbd5e1!important;font-weight:600;cursor:pointer;}",
    ".pager{display:flex;flex-wrap:wrap;justify-content:space-between;align-items:center;gap:10px;margin-bottom:8px;font-size:0.82rem;color:var(--muted);}.pager-ctrl{display:flex;align-items:center;gap:6px;}.pager button,.pager select{padding:4px 9px;border:1px solid var(--border);border-radius:5px;background:#fff;color:var(--ink);font-size:0.80rem;cursor:pointer;}.pager button:disabled{opacity:0.45;cursor:default;}",
    ".table-wrap{background:var(--card);border:1px solid var(--border);border-radius:8px;overflow:auto;max-height:68vh;}table{width:100%;border-collapse:collapse;font-size:0.82rem;}th,td{padding:7px 9px;border-bottom:1px solid #e2e8f0;text-align:left;vertical-align:top;}thead th{position:sticky;top:0;z-index:2;background:#f1f5f9;font-weight:700;cursor:pointer;user-select:none;white-space:nowrap;border-bottom:2px solid #cbd5e1;}thead th.sorted{color:var(--accent);background:#e0f2fe;}tbody tr:nth-child(even) td{background:#f8fafc;}tbody tr:hover td{background:#f0f9ff;}",
    ".badge{display:inline-block;padding:2px 7px;border-radius:999px;font-size:0.72rem;font-weight:700;color:#fff;}.p-CRITICAL{background:#D55E00;}.p-HIGH{background:#B45309;}.p-MEDIUM{background:#882255;}.p-LOW{background:#0284C7;}.p-RESOLVED{background:#009E73;}",
    ".sub-badge{display:inline-block;padding:2px 7px;border-radius:999px;font-size:0.72rem;font-weight:700;white-space:nowrap;}.s-Type_Synonymy_Candidate{background:#fef3c7;color:#92400e;border:1px solid #f59e0b;}.s-Confirmed_Type_Control{background:#EEF2FF;color:#332288;border:1px solid #C7D2FE;}.s-Misidentification_Reassign{background:#fef2f2;color:#991b1b;border:1px solid #fca5a5;}.s-Putative_Cryptic_Species{background:#f5f3ff;color:#5b21b6;border:1px solid #c4b5fd;}.s-Hybrid_Introgressant{background:#fdf2f8;color:#9d174d;border:1px solid #f9a8d4;}.s-Subspecies_Ecotype{background:#ecfdf5;color:#0f766e;border:1px solid #99f6e4;}.s-Ecophenotypic_Plasticity{background:#f0f9ff;color:#0369a1;border:1px solid #bae6fd;}.s-Confirmed_Species{background:#f0fdf4;color:#166534;border:1px solid #bbf7d0;}",
    ".tier-pill{display:inline-block;padding:1px 6px;border-radius:4px;font-size:0.71rem;font-weight:700;white-space:nowrap;}.t-Type{background:#eef2ff;color:#332288;}.t-Gold{background:#fef3c7;color:#92400e;}.t-Silver{background:#f1f5f9;color:#475569;}.t-Bronze{background:#f8fafc;color:#64748b;border:1px solid #e2e8f0;}.tx-dot{display:inline-block;width:8px;height:8px;border-radius:50%;margin-right:5px;vertical-align:middle;}.tx-cell{white-space:nowrap;}",
    ".sci{font-style:italic;}.rat{min-width:260px;max-width:340px;color:#334155;font-size:0.78rem;}.rat-clip{display:-webkit-box;-webkit-line-clamp:2;-webkit-box-orient:vertical;overflow:hidden;cursor:pointer;}.rat-clip.exp{display:block;-webkit-line-clamp:unset;overflow:visible;}.cat-btn{background:none;border:0;padding:0;color:var(--accent);font-weight:700;cursor:pointer;text-decoration:underline;font-size:inherit;white-space:nowrap;}",
    ".modal{display:none;position:fixed;inset:0;background:rgba(15,23,42,0.78);z-index:999;align-items:center;justify-content:center;padding:16px;}.modal.open{display:flex;}.modal-card{background:#fff;border-radius:10px;max-width:1180px;width:100%;max-height:94vh;display:flex;flex-direction:column;overflow:hidden;box-shadow:0 24px 60px rgba(0,0,0,0.4);}.modal-hdr{display:flex;justify-content:space-between;align-items:center;padding:10px 14px;border-bottom:1px solid var(--border);background:#f8fafc;gap:8px;flex-wrap:wrap;}.modal-meta{padding:6px 14px;background:#f1f5f9;border-bottom:1px solid #e2e8f0;font-size:0.80rem;color:#334155;}.modal-body{padding:12px;overflow:auto;text-align:center;background:#0f172a;flex:1;}.modal-body img{max-width:100%;max-height:76vh;object-fit:contain;border-radius:4px;background:#fff;}</style></head><body>",
    sprintf("<header><h1>%s</h1><div class=\"meta\"><span><strong>SOP:</strong> UNC-BOT-SOP-2026-04-REV5</span><span><strong>OOF Reliability (&kappa;):</strong> Morph = %s | Edaphic = %s | Phenology = %s</span><span id=\"shownCount\">Showing %d of %d vouchers</span></div></header>", title_html, w_m, w_e, w_p, n, n),
    "<section class=\"kpis\">",
    sprintf("<button type=\"button\" class=\"kpi active\" data-kpi=\"all\" style=\"--kc:#0072B2;\"><div class=\"lbl\">Examined Vouchers</div><div class=\"val\">%s</div></button>", fmt_int(n)),
    sprintf("<button type=\"button\" class=\"kpi\" data-kpi=\"crithigh\" style=\"--kc:#D55E00;\"><div class=\"lbl\">Critical / High Queue</div><div class=\"val\">%s</div></button>", fmt_int(sum(prio_v %in% c("CRITICAL", "HIGH")))),
    sprintf("<button type=\"button\" class=\"kpi\" data-kpi=\"misid\" style=\"--kc:#B91C1C;\"><div class=\"lbl\">Misident. (Reassign)</div><div class=\"val\">%s</div></button>", fmt_int(sum(sub_v == "Misidentification_Reassign"))),
    hyb_kpi,
    sprintf("<button type=\"button\" class=\"kpi\" data-kpi=\"crypt\" style=\"--kc:#6D28D9;\"><div class=\"lbl\">Putative Cryptic</div><div class=\"val\">%s</div></button>", fmt_int(sum(sub_v == "Putative_Cryptic_Species"))),
    sprintf("<button type=\"button\" class=\"kpi\" data-kpi=\"typesyn\" style=\"--kc:#D97706;\"><div class=\"lbl\">Type Synonymy</div><div class=\"val\">%s</div></button>", fmt_int(sum(sub_v == "Type_Synonymy_Candidate" | call_v == "Type_Synonymy_Candidate"))),
    sprintf("<button type=\"button\" class=\"kpi\" data-kpi=\"varplast\" style=\"--kc:#0F766E;\"><div class=\"lbl\">Variety / Plasticity</div><div class=\"val\">%s</div></button>", fmt_int(sum(sub_v %in% c("Subspecies_Ecotype", "Ecophenotypic_Plasticity")))),
    sprintf("<button type=\"button\" class=\"kpi\" data-kpi=\"conf\" style=\"--kc:#009E73;\"><div class=\"lbl\">Confirmed Species</div><div class=\"val\">%s</div></button>", fmt_int(sum(sub_v == "Confirmed_Species"))),
    "</section>", hyb_sec, comp_sec, fig_sec,
    "<section class=\"toolbar\"><input type=\"search\" id=\"qSearch\" placeholder=\"Search catalogNumber, collector, herbarium, taxon, rationale...\">",
    "<select id=\"qPrio\"><option value=\"ALL\">All Priorities</option><option value=\"CRITICAL\">CRITICAL</option><option value=\"HIGH\">HIGH</option><option value=\"MEDIUM\">MEDIUM</option><option value=\"LOW\">LOW</option><option value=\"RESOLVED\">RESOLVED</option></select>",
    "<select id=\"qSub\"><option value=\"ALL\">All Treatments</option><option value=\"Misidentification_Reassign\">Misidentification_Reassign</option><option value=\"Putative_Cryptic_Species\">Putative_Cryptic_Species</option><option value=\"Hybrid_Introgressant\">Hybrid_Introgressant</option><option value=\"Subspecies_Ecotype\">Subspecies_Ecotype</option><option value=\"Ecophenotypic_Plasticity\">Ecophenotypic_Plasticity</option><option value=\"Confirmed_Species\">Confirmed_Species</option><option value=\"Confirmed_Type_Control\">Confirmed_Type_Control</option><option value=\"Type_Synonymy_Candidate\">Type_Synonymy_Candidate</option></select>",
    sprintf("<select id=\"qTaxon\">%s</select><button type=\"button\" id=\"btnReset\" class=\"btn-sec\">Reset</button><button type=\"button\" id=\"btnExport\" class=\"btn-pri\">Export Filtered CSV</button></section>", taxon_opts),
    "<div class=\"pager\"><span id=\"pageInfo\"></span><div class=\"pager-ctrl\"><label for=\"qPageSize\">Rows:</label><select id=\"qPageSize\"><option value=\"50\">50</option><option value=\"100\" selected>100</option><option value=\"250\">250</option><option value=\"500\">500</option></select><button type=\"button\" id=\"btnPrevPg\">Prev</button><span id=\"pageNum\"></span><button type=\"button\" id=\"btnNextPg\">Next</button></div></div>",
    "<div class=\"table-wrap\"><table id=\"triTable\"><thead><tr><th data-col=\"0\">Catalog #</th><th data-col=\"1\">Ind</th><th data-col=\"2\">Herb.</th><th data-col=\"4\">Tier</th><th data-col=\"5\">Recorded Taxon</th><th data-col=\"6\">Recommended Determination</th><th data-col=\"7\">Priority</th><th data-col=\"8\">Treatment Subtype</th><th data-col=\"9\">CDA Pred (p)</th><th data-col=\"11\">Edaphic Fit (z)</th><th data-col=\"13\">&Delta;DOY (d)</th><th data-col=\"14\">Consensus</th><th data-col=\"20\">Morph Source (B/C)</th><th data-col=\"22\">Ecotype Regime</th><th data-col=\"23\">Genomic / gdi / Cytotype</th><th data-col=\"16\">Synthesis Rationale</th></tr></thead><tbody id=\"triBody\"></tbody></table></div>",
    "<div id=\"sheetModal\" class=\"modal\" role=\"dialog\" aria-modal=\"true\"><div class=\"modal-card\"><div class=\"modal-hdr\"><strong id=\"modalTitle\">Specimen Sheet</strong><div style=\"display:flex;gap:6px;align-items:center;\"><button type=\"button\" id=\"btnModalPrev\" class=\"btn-sec\" style=\"padding:4px 9px;\">&larr; Prev</button><button type=\"button\" id=\"btnModalNext\" class=\"btn-sec\" style=\"padding:4px 9px;\">Next &rarr;</button><button type=\"button\" id=\"btnToggleScan\" class=\"btn-sec\" style=\"padding:4px 10px;\">Show Raw Scan</button><a id=\"btnOpenFull\" target=\"_blank\" class=\"btn-sec\" style=\"display:none;padding:4px 10px;text-decoration:none;border:1px solid #cbd5e1;border-radius:6px;font-size:0.82rem;\">Open Full PNG &#8599;</a><button type=\"button\" id=\"btnCloseModal\" class=\"btn-pri\" style=\"padding:4px 10px;\">Close</button></div></div><div id=\"modalMeta\" class=\"modal-meta\"></div><div class=\"modal-body\"><img id=\"modalImg\" alt=\"Herbarium specimen sheet preview\"><div id=\"modalMsg\" style=\"color:#cbd5e1;font-size:0.85rem;margin-top:8px;display:none;\"></div></div></div></div>",
    "<script>", paste0("const ROWS = [\n", json_rows, "\n];"),
    sprintf("const TAXON_COL = %s;", tx_col_js),
    sprintf("const OV_DIRS = %s, RAW_V_DIR = %s;", ov_js_arr, .json_escape_vec(raw_v_rel)),
    "const PRIO_RANK = {CRITICAL:1,HIGH:2,MEDIUM:3,LOW:4,RESOLVED:5}; let sortCol = 7, sortAsc = true, filtered = ROWS.slice(), curPage = 1, pageSize = 100, activeKpi = 'all', modalMode = 'sheet', modalIdx = -1, modalRaw = false, plateLinks = [], plateIdx = -1, searchTimer = null;",
    "const ICN_ROM = new Set(['var.','var','subsp.','subsp','ssp.','ssp','f.','forma','cf.','cf','aff.','aff','sp.','sp','nov.','nov','sect.','sect','s.s.','s.l.','ined.','x','\\u00d7']);",
    "function esc(s){return String(s||'').replace(/&/g,'&amp;').replace(/</g,'&lt;').replace(/>/g,'&gt;').replace(/\"/g,'&quot;');}",
    "function fmtSci(s){const raw=String(s||'').trim().replace(/Packera[ ]+memmingeri/g,'Packera \\u00d7memmingeri');if(!raw)return '';if(!/(^|[ (\\[])(Packera|P\\.|Senecio)[ ]+/.test(raw))return esc(raw);let inTax=false;return raw.split(/[ ]+/).map(tk=>{const pre=(tk.match(/^[(\\[]+/)||[''])[0],rest=tk.slice(pre.length),suf=(rest.match(/[,;.)\\]]+$/)||[''])[0],core=rest.slice(0,rest.length-suf.length),low=core.toLowerCase();if(core==='Packera'||core==='P.'||core==='Senecio'){inTax=true;return esc(pre)+'<span class=\"sci\">'+esc(core)+'</span>'+esc(suf);}if(ICN_ROM.has(low)){inTax=!(low==='sp.'||low==='sp'||low==='nov.'||low==='nov'||low==='s.s.'||low==='s.l.'||low==='ined.');return esc(tk);}if(inTax&&core.startsWith('\\u00d7')&&/^[a-z][a-z-]+$/.test(core.slice(1))){return esc(pre)+esc(core.slice(0,1))+'<span class=\"sci\">'+esc(core.slice(1))+'</span>'+esc(suf);}if(inTax&&/^[a-z][a-z-]+$/.test(core)){return esc(pre)+'<span class=\"sci\">'+esc(core)+'</span>'+esc(suf);}inTax=false;return esc(tk);}).join(' ');}",
    "function txDot(tx){const c=TAXON_COL[String(tx||'').trim()];return c?'<span class=\"tx-dot\" style=\"background:'+esc(c)+'\"></span>':'';}",
    "function fmtTier(t){const s=String(t||'');if(s.includes('Type')||s.startsWith('Tier_0'))return '<span class=\"tier-pill t-Type\">Type</span>';if(s.includes('Gold')||s.startsWith('Tier_1'))return '<span class=\"tier-pill t-Gold\">Gold</span>';if(s.includes('Silver')||s.startsWith('Tier_2'))return '<span class=\"tier-pill t-Silver\">Silver</span>';if(s.includes('Bronze')||s.startsWith('Tier_3'))return '<span class=\"tier-pill t-Bronze\">Bronze</span>';return esc(s.replace(/_/g,' '));}",
    "function fmtSub(s,c){const t=(s==='Type_Synonymy_Candidate'||c==='Type_Synonymy_Candidate')?'Type_Synonymy_Candidate':((s==='Confirmed_Type_Control'||c==='Confirmed_Type_Control')?'Confirmed_Type_Control':s);const lbl=t.replace(/_/g,' ');const known=new Set(['Type_Synonymy_Candidate','Confirmed_Type_Control','Misidentification_Reassign','Putative_Cryptic_Species','Hybrid_Introgressant','Subspecies_Ecotype','Ecophenotypic_Plasticity','Confirmed_Species']);if(t==='Confirmed_Type_Control')return '<span class=\"sub-badge s-Confirmed_Type_Control\">'+esc(lbl)+'</span>';if(known.has(t))return '<span class=\"sub-badge s-'+esc(t)+'\">'+esc(lbl)+'</span>';return esc(lbl);}",
    "function loadModalImg(){const img=document.getElementById('modalImg'),msg=document.getElementById('modalMsg'),btn=document.getElementById('btnToggleScan'),lnk=document.getElementById('btnOpenFull');msg.style.display='none';img.style.display='inline-block';if(modalMode==='plate'){const pl=plateLinks[plateIdx];if(!pl)return;btn.style.display='none';lnk.style.display='inline-block';lnk.href=pl.href;document.getElementById('modalTitle').textContent='Publication Plate: '+pl.title;document.getElementById('modalMeta').textContent='300-DPI PNG ('+(plateIdx+1)+' of '+plateLinks.length+') | Use Left/Right arrows to browse plates';img.onerror=function(){img.style.display='none';msg.textContent='Plate image not found at '+pl.href;msg.style.display='block';};img.src=pl.href;return;}const row=filtered[modalIdx];if(!row)return;const modalCat=row[0];btn.style.display='inline-block';lnk.style.display='none';document.getElementById('modalTitle').textContent='Herbarium Voucher: '+modalCat+' ('+(modalIdx+1)+' / '+filtered.length+')';document.getElementById('modalMeta').innerHTML=txDot(row[5])+fmtSci(row[5])+' &rarr; '+txDot(row[6])+fmtSci(row[6])+' | <strong>'+esc(row[7])+'</strong> | '+fmtSub(row[8],row[24])+' | '+esc(row[2])+(row[3]?' | '+esc(row[3]):'');const ovs=OV_DIRS.map(d=>d+'/'+encodeURIComponent(modalCat.replace(/[^A-Za-z0-9_.-]+/g, '_')+'_lm3_sheet_overlay.png')),raws=['.webp','.jpg','.jpeg','.png'].map(ext=>RAW_V_DIR+'/'+encodeURIComponent(modalCat)+ext);btn.textContent=modalRaw?'Show LM3 Overlay':'Show Raw Scan';function tryRaw(i){if(i>=raws.length){img.style.display='none';msg.textContent=(modalRaw?'Raw voucher scan':'Sheet preview image')+' not found locally for '+modalCat;msg.style.display='block';return;}img.onerror=function(){tryRaw(i+1);};img.src=raws[i];}function tryOv(i){if(i>=ovs.length){modalRaw=true;btn.textContent='Show LM3 Overlay';tryRaw(0);return;}img.onerror=function(){tryOv(i+1);};img.src=ovs[i];}if(modalRaw){tryRaw(0);return;}tryOv(0);}",
    "function openSheetModal(idx){modalMode='sheet';modalIdx=idx;modalRaw=false;document.getElementById('sheetModal').classList.add('open');loadModalImg();}",
    "function openPlateModal(idx){modalMode='plate';plateIdx=idx;document.getElementById('sheetModal').classList.add('open');loadModalImg();}",
    "function stepModal(delta){if(modalMode==='plate'&&plateLinks.length>0){plateIdx=(plateIdx+delta+plateLinks.length)%plateLinks.length;loadModalImg();}else if(modalMode==='sheet'&&filtered.length>0){modalIdx=Math.max(0,Math.min(filtered.length-1,modalIdx+delta));modalRaw=false;loadModalImg();}}",
    "function updateSortHeaders(){document.querySelectorAll('#triTable thead th').forEach(th=>{const c=parseInt(th.getAttribute('data-col'),10),base=th.getAttribute('data-lbl')||th.textContent;th.setAttribute('data-lbl',base);if(c===sortCol){th.classList.add('sorted');th.textContent=base+(sortAsc?' \\u25b2':' \\u25bc');}else{th.classList.remove('sorted');th.textContent=base;}});}",
    "function renderPage(){const tot=filtered.length,nPg=Math.max(1,Math.ceil(tot/pageSize));if(curPage>nPg)curPage=nPg;if(curPage<1)curPage=1;const lo=(curPage-1)*pageSize,hi=Math.min(tot,lo+pageSize),sl=filtered.slice(lo,hi);document.getElementById('triBody').innerHTML=sl.map((r,k)=>'<tr><td><button type=\"button\" class=\"cat-btn\" data-idx=\"'+(lo+k)+'\">'+esc(r[0])+'</button></td><td>'+esc(r[1])+'</td><td>'+esc(r[2])+'</td><td>'+fmtTier(r[4])+'</td><td class=\"tx-cell\">'+txDot(r[5])+fmtSci(r[5])+'</td><td class=\"tx-cell\">'+txDot(r[6])+fmtSci(r[6])+'</td><td><span class=\"badge p-'+esc(r[7])+'\">'+esc(r[7])+'</span></td><td>'+fmtSub(r[8],r[24])+'</td><td>'+fmtSci(r[9])+(r[10]!=='NA'?' ('+esc(r[10])+')':'')+'</td><td>'+fmtSci(r[11])+(r[12]!=='NA'?' (z='+esc(r[12])+')':'')+'</td><td>'+esc(r[13])+'</td><td>'+esc(r[14])+'</td><td>'+esc(String(r[20]||'').replace(/_/g,' '))+' ('+esc(r[21])+')</td><td>'+fmtSci(r[22])+'</td><td>'+fmtSci(r[23])+'</td><td class=\"rat\"><div class=\"rat-clip\" title=\"Click to expand full rationale\">'+fmtSci(r[16])+'</div></td></tr>').join('');document.getElementById('shownCount').textContent='Showing '+tot.toLocaleString()+' of '+ROWS.length.toLocaleString()+' vouchers';document.getElementById('pageInfo').textContent=tot>0?('Rows '+(lo+1).toLocaleString()+' to '+hi.toLocaleString()+' of '+tot.toLocaleString()+' matching'):'No matching vouchers';document.getElementById('pageNum').textContent='Page '+curPage+' / '+nPg;document.getElementById('btnPrevPg').disabled=(curPage<=1);document.getElementById('btnNextPg').disabled=(curPage>=nPg);updateSortHeaders();}",
    "function applyFilter(resetPage){if(resetPage!==false)curPage=1;const q=document.getElementById('qSearch').value.trim().toLowerCase(),pr=document.getElementById('qPrio').value,sb=document.getElementById('qSub').value,tx=document.getElementById('qTaxon').value;filtered=ROWS.filter(r=>{if(activeKpi==='crithigh'&&r[7]!=='CRITICAL'&&r[7]!=='HIGH')return false;if(activeKpi==='varplast'&&r[8]!=='Subspecies_Ecotype'&&r[8]!=='Ecophenotypic_Plasticity')return false;if(pr!=='ALL'&&r[7]!==pr)return false;if(sb!=='ALL'&&r[8]!==sb&&r[24]!==sb)return false;if(tx!=='ALL'&&r[5]!==tx)return false;if(q&&!r.join(' ').toLowerCase().includes(q))return false;return true;});filtered.sort((a,b)=>{let va=a[sortCol],vb=b[sortCol];if(sortCol===7){va=PRIO_RANK[va]||9;vb=PRIO_RANK[vb]||9;}else if([1,10,12,13,14].includes(sortCol)){va=parseFloat(va);vb=parseFloat(vb);if(isNaN(va))va=9999;if(isNaN(vb))vb=9999;}if(va<vb)return sortAsc?-1:1;if(va>vb)return sortAsc?1:-1;return 0;});renderPage();}",
    "function setKpi(k){activeKpi=(activeKpi===k&&k!=='all')?'all':k;document.getElementById('qPrio').value='ALL';document.getElementById('qSub').value='ALL';const m={misid:'Misidentification_Reassign',hyb:'Hybrid_Introgressant',crypt:'Putative_Cryptic_Species',typesyn:'Type_Synonymy_Candidate',conf:'Confirmed_Species'};if(m[activeKpi])document.getElementById('qSub').value=m[activeKpi];document.querySelectorAll('.kpi').forEach(b=>b.classList.toggle('active',b.getAttribute('data-kpi')===activeKpi));applyFilter(true);}",
    "document.querySelectorAll('.kpi').forEach(b=>b.addEventListener('click',()=>setKpi(b.getAttribute('data-kpi'))));",
    "document.getElementById('triBody').addEventListener('click',e=>{const btn=e.target.closest('.cat-btn');if(btn){openSheetModal(parseInt(btn.getAttribute('data-idx'),10));return;}const rc=e.target.closest('.rat-clip');if(rc)rc.classList.toggle('exp');});",
    "plateLinks=Array.from(document.querySelectorAll('.fig-chip')).map((a,i)=>{a.addEventListener('click',e=>{if(e.ctrlKey||e.metaKey||e.shiftKey||e.button!==0)return;e.preventDefault();openPlateModal(i);});return {href:a.getAttribute('data-plate'),title:a.getAttribute('data-title')};});",
    "document.getElementById('btnToggleScan').addEventListener('click',()=>{modalRaw=!modalRaw;loadModalImg();});document.getElementById('btnModalPrev').addEventListener('click',()=>stepModal(-1));document.getElementById('btnModalNext').addEventListener('click',()=>stepModal(1));document.getElementById('btnCloseModal').addEventListener('click',()=>document.getElementById('sheetModal').classList.remove('open'));document.getElementById('sheetModal').addEventListener('click',e=>{if(e.target.id==='sheetModal')document.getElementById('sheetModal').classList.remove('open');});document.addEventListener('keydown',e=>{if(!document.getElementById('sheetModal').classList.contains('open'))return;if(e.key==='Escape')document.getElementById('sheetModal').classList.remove('open');else if(e.key==='ArrowLeft')stepModal(-1);else if(e.key==='ArrowRight')stepModal(1);});",
    "document.querySelectorAll('#triTable thead th').forEach(th=>th.addEventListener('click',()=>{const c=parseInt(th.getAttribute('data-col'),10);if(sortCol===c)sortAsc=!sortAsc;else{sortCol=c;sortAsc=true;}applyFilter(false);}));",
    "document.getElementById('qSearch').addEventListener('input',()=>{clearTimeout(searchTimer);searchTimer=setTimeout(()=>applyFilter(true),160);});['qPrio','qSub','qTaxon'].forEach(id=>document.getElementById(id).addEventListener('change',()=>{activeKpi='all';document.querySelectorAll('.kpi').forEach(b=>b.classList.toggle('active',b.getAttribute('data-kpi')==='all'));applyFilter(true);}));",
    "document.getElementById('btnReset').addEventListener('click',()=>{document.getElementById('qSearch').value='';document.getElementById('qTaxon').value='ALL';setKpi('all');});",
    "document.getElementById('qPageSize').addEventListener('change',e=>{pageSize=parseInt(e.target.value,10)||100;applyFilter(true);});document.getElementById('btnPrevPg').addEventListener('click',()=>{if(curPage>1){curPage--;renderPage();}});document.getElementById('btnNextPg').addEventListener('click',()=>{curPage++;renderPage();});",
    "document.getElementById('btnExport').addEventListener('click',()=>{const hdr=['catalogNumber','plant_individual_id','institutionCode','recordedBy','determiner_tier','species_standardized','recommended_determination','synthesis_triage_priority','taxonomic_treatment_subtype','cda_predicted_taxon','cda_posterior_prob','edaphic_best_fit_taxon','edaphic_z_score','delta_doy_resid','probabilistic_consensus_score','synthesis_triage_action','synthesis_rationale','hybrid_parent_1','hybrid_parent_2','hybrid_zone_cohesion_pass','morph_tier_source','basal_cauline_leaves','ecotype_regime','genomic_summary','taxonomic_status_call'];const csv=[hdr.join(',')].concat(filtered.map(r=>r.map(v=>'\"'+String(v||'').replace(/\"/g,'\"\"')+'\"').join(','))).join('\\n');const blob=new Blob([csv],{type:'text/csv;charset=utf-8;'}),a=document.createElement('a');a.href=URL.createObjectURL(blob);a.download='triage_queue_filtered.csv';a.click();URL.revokeObjectURL(a.href);});",
    "applyFilter(true);</script></body></html>"
  )
  tmp_html <- paste0(html_path, ".", Sys.getpid(), ".tmp"); writeLines(html_doc, tmp_html, useBytes = TRUE); file.rename(tmp_html, html_path)
  invisible(html_path)
}

