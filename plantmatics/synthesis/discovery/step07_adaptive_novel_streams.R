if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
# ==============================================================================
# Module: plantmatics/synthesis/discovery/step07_adaptive_novel_streams.R
# Polymorphic, genus-agnostic stream evaluators, Scale Calibration Firewall,
# Single-Locus Sanger Corroboration Cap, 4 Evolutionary Mode Rank Adjudicators,
# and 12-Bauplan collection checklists for Step 07 Putative Novel Taxa.
# Pure POSIX ERE compliant.
# ==============================================================================

.as_sp_nov_mask_r <- function(x) {
  v <- tolower(trimws(ifelse(is.na(x), "", as.character(x))))
  (v == "unknown") | grepl("(^|[^a-z])sp\\.?[[:space:]]+nov\\.?([^a-z]|$)", v)
}

load_step07_evidence_manifest_r <- function(manifest_path = NULL) {
  if (is.null(manifest_path) || !nzchar(trimws(as.character(manifest_path)))) return(list())
  p <- trimws(as.character(manifest_path))
  if (!file.exists(p) || !requireNamespace("jsonlite", quietly = TRUE)) return(list())
  tryCatch(jsonlite::fromJSON(p, simplifyVector = TRUE), error = function(e) list())
}

resolve_adaptive_target_genus_r <- function(df, manifest = NULL, target_genus = NULL) {
  tg <- if (!is.null(target_genus) && nzchar(trimws(as.character(target_genus)))) trimws(as.character(target_genus)) else ""
  if (!nzchar(tg) && is.list(manifest) && !is.null(manifest$target_genus) && nzchar(trimws(as.character(manifest$target_genus)))) {
    tg <- trimws(as.character(manifest$target_genus))
  }
  if (!nzchar(tg) && exists("resolve_target_genus_r", mode = "function")) {
    tg_env <- Sys.getenv("PLANTMATICS_TARGET_GENUS", unset = "")
    if (nzchar(trimws(tg_env))) tg <- trimws(tg_env)
  }
  if (!nzchar(tg) && is.data.frame(df) && nrow(df) > 0L && "species_standardized" %in% names(df)) {
    sp_v <- trimws(as.character(df$species_standardized))
    sp_v <- sp_v[!is.na(sp_v) & nzchar(sp_v) & tolower(sp_v) != "unknown"]
    if (length(sp_v) > 0L) {
      gen_v <- sub("[[:space:]].*$", "", sp_v)
      gen_v <- gen_v[grepl("^[A-Z][a-z]+$", gen_v)]
      if (length(gen_v) > 0L) tg <- names(sort(table(gen_v), decreasing = TRUE))[1L]
    }
  }
  if (nzchar(tg)) tg else "Packera"
}

.bauplan_checklist_map_r <- function(bauplan_id = "herb_rosette_cauline") {
  bp <- tolower(trimws(as.character(if (is.null(bauplan_id)) "herb_rosette_cauline" else bauplan_id)))
  switch(
    bp,
    graminoid_cyperoid_culm = list(
      morph = "Collect mature culm with intact leaf sheath, ligule, and mature perigynia/spikelets",
      pheno = "Collect fruiting spikelet or perigynium maturity voucher"
    ),
    woody_simple_branch = list(
      morph = "Collect mature sun-exposed branchlet with intact lamina, petiole, and winter buds/fruit",
      pheno = "Collect flowering catkin/inflorescence or mature fruiting voucher"
    ),
    lycophyte_monilophyte_frond = list(
      morph = "Collect complete fertile frond including rhizome scales, stipe, pinnae, and intact sori/indusia",
      pheno = "Collect fertile sporulating frond with mature sporangia"
    ),
    gymnosperm_shoot_cone = list(
      morph = "Collect mature needle fascicles/shoot scales paired with intact seed cone",
      pheno = "Collect pollen-cone shedding or seed-cone maturation voucher"
    ),
    compound_leaf_eudicot = list(
      morph = "Collect complete compound leaf with intact rachis, stipules, and terminal/lateral leaflets",
      pheno = "Collect active-anthesis flowering or mature pod/fruit voucher"
    ),
    petaloid_geophyte_monocot = list(
      morph = "Collect intact subterranean bulb/corm with complete leaf blade and pressed perianth",
      pheno = "Collect peak-anthesis perianth voucher"
    ),
    herb_cauline_only = list(
      morph = "Collect mid-stem herbaceous shoot with intact cauline leaves and petioles",
      pheno = "Collect active-anthesis flowering voucher"
    ),
    succulent_stem_cladode = list(
      morph = "Collect calibrated photograph and section of mature cladode with areoles and spines",
      pheno = "Collect open flower or mature pericarpel/fruit voucher"
    ),
    vine_liana_twiner = list(
      morph = "Collect adult sun-climbing stem node with intact tendrils and mature lamina",
      pheno = "Collect flowering raceme/cyme or mature fruiting liana voucher"
    ),
    aquatic_macrophyte = list(
      morph = "Collect and label floating and submerged leaves separately on calibrated archival sheets",
      pheno = "Collect emergent flowering spike or turion/fruiting voucher"
    ),
    epiphyte_parasite_reduced = list(
      morph = "Collect host-tagged floral/bract specimen with intact pseudobulb or scale-leaf stem and scale bar",
      pheno = "Collect peak-anthesis floral voucher documenting host taxon"
    ),
    list(
      morph = "Collect well-pressed basal rosette voucher",
      pheno = "Collect active-anthesis flowering voucher"
    )
  )
}

resolve_scale_calibrated_flag_r <- function(df, er, manifest = NULL, scale_calibrated_mm = NULL) {
  if (!is.null(scale_calibrated_mm) && !is.na(scale_calibrated_mm)) return(isTRUE(scale_calibrated_mm))
  if (is.list(manifest) && !is.null(manifest$scale_calibrated_mm) && !is.na(manifest$scale_calibrated_mm)) {
    return(isTRUE(manifest$scale_calibrated_mm))
  }
  if (is.data.frame(df) && length(er) > 0L) {
    if ("scale_calibration_status" %in% names(df)) {
      st <- tolower(trimws(as.character(df$scale_calibration_status[er])))
      st <- st[!is.na(st) & nzchar(st)]
      if (length(st) > 0L && all(grepl("uncalibrated|pixel_only|scale_free", st))) return(FALSE)
    }
    if ("scale_calibrated_mm" %in% names(df)) {
      sv <- as.logical(df$scale_calibrated_mm[er])
      if (any(!is.na(sv)) && !any(sv, na.rm = TRUE)) return(FALSE)
    }
  }
  TRUE
}

.eval_coord_space_z_r <- function(df, ref_idx, er_m, sister_eff, coord_cols, ext_df = NULL, cats_e = character(0)) {
  if (!is.null(ext_df) && is.data.frame(ext_df) && nrow(ext_df) > 0L) {
    id_col <- intersect(c("novel_entity_id", "catalogNumber", "taxon", "species_standardized"), names(ext_df))[1L]
    c_cols <- intersect(coord_cols, names(ext_df))
    if (!is.na(id_col) && length(c_cols) >= 2L) {
      ext_ids <- toupper(trimws(as.character(ext_df[[id_col]])))
      q_rows <- which(ext_ids %in% toupper(cats_e))
      r_rows <- setdiff(seq_len(nrow(ext_df)), q_rows)
      if ("species_standardized" %in% names(ext_df) && nzchar(sister_eff)) {
        sis_r <- which(trimws(as.character(ext_df$species_standardized)) == sister_eff)
        if (length(sis_r) >= 3L) r_rows <- sis_r
      }
      if (length(q_rows) >= 1L && length(r_rows) >= 3L) {
        zs <- numeric(0)
        for (cc in c_cols) {
          vq <- suppressWarnings(as.numeric(ext_df[[cc]][q_rows])); vq <- vq[is.finite(vq)]
          vr <- suppressWarnings(as.numeric(ext_df[[cc]][r_rows])); vr <- vr[is.finite(vr)]
          if (length(vq) < 1L || length(vr) < 3L) next
          sc <- stats::mad(vr, constant = 1.4826)
          if (!is.finite(sc) || sc < 1e-6) sc <- stats::sd(vr)
          if (!is.finite(sc) || sc < 1e-6) next
          zs <- c(zs, min(8.0, abs(stats::median(vq) - stats::median(vr)) / sc))
        }
        if (length(zs) >= 2L) return(round(sqrt(mean(zs^2)), 3))
      }
    }
  }
  c_df <- intersect(coord_cols, names(df))
  if (length(c_df) < 2L || length(er_m) == 0L || length(ref_idx) < 3L) return(NA_real_)
  sp_r <- trimws(as.character(df$species_standardized))
  r_use <- if (nzchar(sister_eff) && sum(sp_r[ref_idx] == sister_eff, na.rm = TRUE) >= 3L) ref_idx[sp_r[ref_idx] == sister_eff] else ref_idx
  zs <- numeric(0)
  for (cc in c_df) {
    vq <- suppressWarnings(as.numeric(df[[cc]][er_m])); vq <- vq[is.finite(vq)]
    vr <- suppressWarnings(as.numeric(df[[cc]][r_use])); vr <- vr[is.finite(vr)]
    if (length(vq) < 1L || length(vr) < 3L) next
    sc <- stats::mad(vr, constant = 1.4826)
    if (!is.finite(sc) || sc < 1e-6) sc <- stats::sd(vr)
    if (!is.finite(sc) || sc < 1e-6) next
    zs <- c(zs, min(8.0, abs(stats::median(vq) - stats::median(vr)) / sc))
  }
  if (length(zs) < 2L) NA_real_ else round(sqrt(mean(zs^2)), 3)
}

eval_polymorphic_morph_stream_r <- function(
  df, ref_idx, er_m, sister_eff, base_s1, base_tier, m_extra,
  scale_calibrated_mm = TRUE, gpa_df = NULL, famd_df = NULL, cats_e = character(0), eid = ""
) {
  s1_out <- base_s1
  tier_out <- base_tier
  size_z <- m_extra$size_z_vs_sister
  morph_d <- m_extra$morph_D_vs_sister
  note <- ""

  # Scale Calibration Firewall: suppress metric size_z when uncalibrated
  if (!isTRUE(scale_calibrated_mm)) {
    size_z <- NA_real_
    note <- "Scale_Calibration_Firewall_Active(mm_size_tests_skipped)"
  }

  # Polymorphic fallback 1: Procrustes GPA shape tangent space
  if (identical(s1_out, "MISSING")) {
    gpa_z <- .eval_coord_space_z_r(
      df, ref_idx, er_m, sister_eff,
      c("GPA_PC1", "GPA_PC2", "GPA_PC3", "GPA_PC4", "gpa_pc1", "gpa_pc2", "gpa_pc3"),
      ext_df = gpa_df, cats_e = c(cats_e, eid)
    )
    if (is.finite(gpa_z)) {
      tier_out <- "PROCRUSTES_GPA_SHAPE"
      if (!is.finite(morph_d)) morph_d <- gpa_z
      s1_out <- if (gpa_z >= 2.2) "DIVERGENT" else if (gpa_z >= 1.35) "PARTIAL" else "NESTED"
    }
  }

  # Polymorphic fallback 2: Mixed Continuous + Discrete FAMD / Gower ordination
  if (identical(s1_out, "MISSING")) {
    famd_z <- .eval_coord_space_z_r(
      df, ref_idx, er_m, sister_eff,
      c("FAMD_1", "FAMD_2", "FAMD_3", "FAMD_4", "famd_dim1", "famd_dim2", "gower_pcoa1", "gower_pcoa2"),
      ext_df = famd_df, cats_e = c(cats_e, eid)
    )
    if (is.finite(famd_z)) {
      tier_out <- "MIXED_FAMD_GOWER"
      if (!is.finite(morph_d)) morph_d <- famd_z
      s1_out <- if (famd_z >= 2.2) "DIVERGENT" else if (famd_z >= 1.35) "PARTIAL" else "NESTED"
    }
  }

  list(s1_morph = s1_out, morph_tier = tier_out, size_z_vs_sister = size_z, morph_D_vs_sister = morph_d, scale_firewall_note = note)
}

eval_polymorphic_eco_stream_r <- function(
  eid, sister_eff, base_s2, ez_s, soil_contrast_df = NULL, iucn_df = NULL
) {
  s2_out <- base_s2
  ez_out <- ez_s
  eco_tier <- if (identical(base_s2, "MISSING")) "MISSING" else "SPATIAL_RF_EDAPHIC"

  # Fallback 1: Custom User Soil / Habitat PERMANOVA contrast table
  if (!is.null(soil_contrast_df) && is.data.frame(soil_contrast_df) && nrow(soil_contrast_df) > 0L) {
    id_col <- intersect(c("novel_entity_id", "entity_id", "taxon", "group"), names(soil_contrast_df))[1L]
    if (!is.na(id_col)) {
      m <- which(toupper(trimws(as.character(soil_contrast_df[[id_col]]))) == toupper(eid))
      if (length(m) >= 1L) {
        rw <- soil_contrast_df[m[1L], , drop = FALSE]
        pp <- if ("permanova_p" %in% names(rw)) suppressWarnings(as.numeric(rw$permanova_p[1L])) else NA_real_
        r2 <- if ("permanova_r2" %in% names(rw)) suppressWarnings(as.numeric(rw$permanova_r2[1L])) else NA_real_
        sz <- if ("soil_nmds_z" %in% names(rw)) suppressWarnings(as.numeric(rw$soil_nmds_z[1L])) else NA_real_
        if (is.finite(sz) && !is.finite(ez_out)) ez_out <- round(sz, 3)
        st_soil <- if ((is.finite(pp) && pp < 0.05 && (!is.finite(r2) || r2 >= 0.22)) || (is.finite(sz) && sz >= 2.2)) {
          "DIVERGENT"
        } else if ((is.finite(pp) && pp < 0.12) || (is.finite(sz) && sz >= 1.4)) {
          "PARTIAL"
        } else {
          "NESTED"
        }
        if (identical(s2_out, "MISSING") || (identical(s2_out, "NESTED") && st_soil != "NESTED")) {
          s2_out <- st_soil
          eco_tier <- "CUSTOM_SOIL_PERMANOVA"
        }
      }
    }
  }

  # Fallback 2: IUCN EOO/AOO Range & Allopatric Separation metrics
  if (identical(s2_out, "MISSING") && !is.null(iucn_df) && is.data.frame(iucn_df) && nrow(iucn_df) > 0L) {
    id_col <- intersect(c("novel_entity_id", "entity_id", "taxon"), names(iucn_df))[1L]
    if (!is.na(id_col)) {
      m <- which(toupper(trimws(as.character(iucn_df[[id_col]]))) == toupper(eid))
      if (length(m) >= 1L) {
        rw <- iucn_df[m[1L], , drop = FALSE]
        gap_km <- if ("allopatric_gap_km" %in% names(rw)) suppressWarnings(as.numeric(rw$allopatric_gap_km[1L])) else NA_real_
        if (is.finite(gap_km)) {
          s2_out <- if (gap_km >= 250.0) "PARTIAL" else "NESTED"
          eco_tier <- "IUCN_RANGE_ALLOPATRY"
        }
      }
    }
  }

  list(s2_eco = s2_out, edaphic_z_vs_sister = ez_out, eco_evidence_tier = eco_tier)
}

eval_polymorphic_geno_stream_r <- function(
  df, er, eid, base_s4, evo_mode = "bifurcating_sexual_msc",
  single_locus_df = NULL, popgen_fst_df = NULL, ssr_df = NULL
) {
  s4_out <- base_s4
  mol_tier <- if (identical(base_s4, "MISSING")) "MISSING" else "MULTILOCUS_COALESCENT_GDI"
  single_locus_capped <- FALSE
  mol_note <- ""

  fst_thr <- switch(
    tolower(trimws(as.character(evo_mode))),
    allopolyploid_subgenome_reticulation = 0.22,
    apomictic_clonal_microspecies = 0.20,
    homoploid_syngameon = 0.18,
    0.25
  )

  # Fallback 1: Multi-locus PopGen F_ST or SSR/AFLP genetic distances (nuclear multi-locus -> uncapped)
  if (identical(s4_out, "MISSING")) {
    for (cand_df in list(popgen_fst_df, ssr_df)) {
      if (is.null(cand_df) || !is.data.frame(cand_df) || nrow(cand_df) == 0L) next
      id_col <- intersect(c("novel_entity_id", "entity_id", "taxon"), names(cand_df))[1L]
      if (is.na(id_col)) next
      m <- which(toupper(trimws(as.character(cand_df[[id_col]]))) == toupper(eid))
      if (length(m) >= 1L) {
        rw <- cand_df[m[1L], , drop = FALSE]
        fst_v <- if ("fst_vs_sister" %in% names(rw)) suppressWarnings(as.numeric(rw$fst_vs_sister[1L])) else if ("pairwise_fst" %in% names(rw)) suppressWarnings(as.numeric(rw$pairwise_fst[1L])) else NA_real_
        nei_v <- if ("nei_d_vs_sister" %in% names(rw)) suppressWarnings(as.numeric(rw$nei_d_vs_sister[1L])) else NA_real_
        if (is.finite(fst_v) || is.finite(nei_v)) {
          s4_out <- if ((is.finite(fst_v) && fst_v >= fst_thr) || (is.finite(nei_v) && nei_v >= 0.30)) {
            "DIVERGENT"
          } else if ((is.finite(fst_v) && fst_v >= 0.10) || (is.finite(nei_v) && nei_v >= 0.12)) {
            "PARTIAL"
          } else {
            "NESTED"
          }
          mol_tier <- "POPGEN_FST_SSR"
          mol_note <- sprintf("Multi-locus popgen Fst=%s", ifelse(is.finite(fst_v), sprintf("%.3f", fst_v), "NA"))
          break
        }
      }
    }
  }

  # Fallback 2: Single-locus Sanger barcode (ITS / matK / rbcL / trnL-F) ASAP/PTP -> STRICT CAP!
  if (identical(s4_out, "MISSING")) {
    sl_row <- NULL
    if (!is.null(single_locus_df) && is.data.frame(single_locus_df) && nrow(single_locus_df) > 0L) {
      id_col <- intersect(c("novel_entity_id", "entity_id", "taxon"), names(single_locus_df))[1L]
      if (!is.na(id_col)) {
        m <- which(toupper(trimws(as.character(single_locus_df[[id_col]]))) == toupper(eid))
        if (length(m) >= 1L) sl_row <- single_locus_df[m[1L], , drop = FALSE]
      }
    }
    asap_dist <- FALSE; ptp_sup <- NA_real_; k2p_gap <- NA_real_; loc_nm <- "ITS/plastid"
    if (!is.null(sl_row)) {
      if ("asap_partition_distinct" %in% names(sl_row)) asap_dist <- isTRUE(as.logical(sl_row$asap_partition_distinct[1L]))
      if ("ptp_support" %in% names(sl_row)) ptp_sup <- suppressWarnings(as.numeric(sl_row$ptp_support[1L]))
      if ("barcode_gap_k2p" %in% names(sl_row)) k2p_gap <- suppressWarnings(as.numeric(sl_row$barcode_gap_k2p[1L]))
      if ("locus" %in% names(sl_row) && nzchar(trimws(as.character(sl_row$locus[1L])))) loc_nm <- trimws(as.character(sl_row$locus[1L]))
    } else if (is.data.frame(df) && length(er) > 0L && any(c("barcode_gap_k2p", "asap_partition_distinct") %in% names(df))) {
      if ("asap_partition_distinct" %in% names(df)) asap_dist <- any(as.logical(df$asap_partition_distinct[er]), na.rm = TRUE)
      if ("ptp_support" %in% names(df)) ptp_sup <- suppressWarnings(max(as.numeric(df$ptp_support[er]), na.rm = TRUE))
      if ("barcode_gap_k2p" %in% names(df)) k2p_gap <- suppressWarnings(max(as.numeric(df$barcode_gap_k2p[er]), na.rm = TRUE))
    }
    if (isTRUE(asap_dist) || is.finite(ptp_sup) || is.finite(k2p_gap)) {
      single_locus_capped <- TRUE
      mol_tier <- "SINGLE_LOCUS_BARCODE"
      s4_out <- if ((isTRUE(asap_dist) && (!is.finite(ptp_sup) || ptp_sup >= 0.80)) || (is.finite(k2p_gap) && k2p_gap >= 0.02)) {
        "DIVERGENT"
      } else if ((is.finite(k2p_gap) && k2p_gap >= 0.008) || (is.finite(ptp_sup) && ptp_sup >= 0.50)) {
        "PARTIAL"
      } else {
        "NESTED"
      }
      mol_note <- sprintf("Single-locus %s barcode cap active (nuclear multi-locus corroboration required)", loc_nm)
    }
  }

  list(s4_geno = s4_out, molecular_evidence_tier = mol_tier, single_locus_capped = single_locus_capped, molecular_caveat = mol_note)
}

adjudicate_evolutionary_mode_rank_r <- function(
  evo_mode, target_genus, eid, target_parent,
  s1_morph, s2_eco, s3_pheno, s4_geno, s5_cyto,
  n_eval, n_div, n_part, n_nest,
  is_allo_4x, is_contemp_hyb, is_sterile_3x, matches_s6b_var, matched_var,
  sec_uncorrob, ref_absent_in_vcf, single_locus_capped,
  ent_pl, ent_pl_lbl, g_p1_e, g_p2_e, g_q12_e, g_fb_e, multi_part_var = FALSE
) {
  em <- tolower(trimws(as.character(if (is.null(evo_mode) || !nzchar(evo_mode)) "bifurcating_sexual_msc" else evo_mode)))
  has_herit_div <- (s1_morph == "DIVERGENT") || (s4_geno == "DIVERGENT") || (s5_cyto == "DIVERGENT")
  has_non_mol_div <- (s1_morph == "DIVERGENT") || (s2_eco == "DIVERGENT") || (s5_cyto == "DIVERGENT")

  # Mode-specific polyploid / apomictic / syngameon overrides
  is_allo_eff <- isTRUE(is_allo_4x) || (
    identical(em, "allopolyploid_subgenome_reticulation") &&
      any(ent_pl %in% c(4L, 6L, 8L)) &&
      (isTRUE(is_contemp_hyb) || (s5_cyto == "DIVERGENT" && (s1_morph == "DIVERGENT" || s2_eco == "DIVERGENT")))
  )
  is_apomict_eff <- identical(em, "apomictic_clonal_microspecies") &&
    (any(ent_pl == 3L) || isTRUE(is_sterile_3x)) &&
    (s1_morph == "DIVERGENT" && (s2_eco %in% c("DIVERGENT", "PARTIAL") || s3_pheno == "DIVERGENT"))
  syngameon_tolerated_hyb <- identical(em, "homoploid_syngameon") &&
    isTRUE(is_contemp_hyb) &&
    (!is.finite(g_q12_e) || g_q12_e < 0.45) &&
    (s1_morph == "DIVERGENT") && (s2_eco == "DIVERGENT")

  if (is_allo_eff) {
    pl_tag <- if (!is.na(ent_pl_lbl) && nzchar(ent_pl_lbl)) ent_pl_lbl else "polyploid"
    par_lbl <- if (nzchar(g_p1_e) && nzchar(g_p2_e)) paste(g_p1_e, "x", g_p2_e) else target_parent
    return(list(
      rec_rank = "Candidate_Allopolyploid_Species",
      rec_label = sprintf("Evaluate stabilized %s allopolyploid species [%s; parents: %s]", pl_tag, eid, par_lbl),
      target_parent = target_parent
    ))
  }
  if (is_apomict_eff) {
    return(list(
      rec_rank = "Candidate_Apomictic_Microspecies",
      rec_label = sprintf("Evaluate cohesive apomictic microspecies %s sp. nov. [%s; nearest: %s]", target_genus, eid, target_parent),
      target_parent = target_parent
    ))
  }
  if (syngameon_tolerated_hyb) {
    rk <- if (isTRUE(single_locus_capped)) "Candidate_New_Species_Pending_Nuclear_Data" else "Recommended_New_Species"
    return(list(
      rec_rank = rk,
      rec_label = sprintf("%s sp. nov. (syngameon cohesion despite localized introgression) [%s; sister: %s]", target_genus, eid, target_parent),
      target_parent = target_parent
    ))
  }
  if (isTRUE(is_contemp_hyb)) {
    hyb_p <- if (nzchar(g_p1_e) && nzchar(g_p2_e) && g_p1_e != g_p2_e) paste(g_p1_e, "x", g_p2_e) else target_parent
    return(list(
      rec_rank = "Recommended_Hybrid_or_Allopolyploid",
      rec_label = sprintf("Evaluate as genetically corroborated hybrid [%s; %s]", eid, hyb_p),
      target_parent = hyb_p
    ))
  }
  if (isTRUE(is_sterile_3x)) {
    return(list(
      rec_rank = "Putative_Triploid_Clone_or_Hybrid",
      rec_label = sprintf("Evaluate sterile triploid clone/hybrid [%s; cf. %s]", eid, target_parent),
      target_parent = target_parent
    ))
  }
  if (isTRUE(matches_s6b_var)) {
    return(list(
      rec_rank = "Matches_Confirmed_Variety",
      rec_label = sprintf("Assign to confirmed Stage 6B variety %s [%s]", matched_var, eid),
      target_parent = target_parent
    ))
  }
  # Strict Single-Locus Sanger Guardrail: uncorroborated single-locus split cannot claim species status
  if (isTRUE(single_locus_capped) && s4_geno == "DIVERGENT" && !has_non_mol_div) {
    return(list(
      rec_rank = "Provisional_Single_Stream_Pending_Evidence",
      rec_label = sprintf("Provisional single-locus barcode split pending morph/eco & nuclear corroboration [%s; nearest: %s]", eid, target_parent),
      target_parent = target_parent
    ))
  }
  if (n_eval <= 1L || isTRUE(sec_uncorrob)) {
    return(list(
      rec_rank = "Provisional_Single_Stream_Pending_Evidence",
      rec_label = sprintf("Provisional %s pending additional streams [nearest: %s]", eid, target_parent),
      target_parent = target_parent
    ))
  }
  if (n_div >= 2L && has_herit_div && s4_geno != "NESTED") {
    if (isTRUE(single_locus_capped)) {
      return(list(
        rec_rank = "Candidate_New_Species_Pending_Nuclear_Data",
        rec_label = sprintf("Candidate %s sp. nov. pending nuclear multi-locus data [%s; nearest: %s]", target_genus, eid, target_parent),
        target_parent = target_parent
      ))
    }
    rk <- if (s4_geno == "DIVERGENT") "Recommended_New_Species" else "Candidate_New_Species_Pending_DNA"
    lbl <- if (s4_geno == "DIVERGENT") {
      sprintf("%s sp. nov. [%s; sister: %s]", target_genus, eid, target_parent)
    } else {
      sprintf("Candidate %s sp. nov. pending DNA [%s; nearest: %s]", target_genus, eid, target_parent)
    }
    return(list(rec_rank = rk, rec_label = lbl, target_parent = target_parent))
  }
  if ((n_div >= 1L && (n_div + n_part) >= 2L && s4_geno != "NESTED") || isTRUE(multi_part_var)) {
    return(list(
      rec_rank = if (isTRUE(multi_part_var) && s4_geno == "MISSING") "Candidate_New_Variety_Pending_DNA" else "Recommended_Infraspecific_Variety",
      rec_label = sprintf("Evaluate as %s var. nov. [%s]", target_parent, eid),
      target_parent = target_parent
    ))
  }
  if (n_div == 0L && (isTRUE(ref_absent_in_vcf) || n_eval < 3L || (s1_morph == "MISSING" && s4_geno == "MISSING"))) {
    return(list(
      rec_rank = "Indeterminate_Pending_Sampling",
      rec_label = sprintf("Indeterminate pending complete multi-stream/VCF sampling [%s; cf. %s]", eid, target_parent),
      target_parent = target_parent
    ))
  }
  if (s4_geno == "NESTED" || (n_div == 0L && n_eval >= 3L && n_nest >= 1L && n_part <= 1L && !isTRUE(ref_absent_in_vcf))) {
    return(list(
      rec_rank = "Conspecific_Synonym",
      rec_label = sprintf("Assign to %s [%s]", target_parent, eid),
      target_parent = target_parent
    ))
  }
  list(
    rec_rank = "Indeterminate_Pending_Sampling",
    rec_label = sprintf("Indeterminate pending corroborating stream [%s; cf. %s]", eid, target_parent),
    target_parent = target_parent
  )
}

build_bauplan_followup_checklist_r <- function(
  bauplan_id, s1_morph, morph_tier, s3_pheno, s4_geno, s5_cyto,
  single_locus_capped, scale_calibrated_mm, g_gdi_e, ref_absent_in_vcf,
  cand_ref_tx, ent_pl, sym_flag_e, sym_cong_e, sym_nov_e
) {
  ck <- .bauplan_checklist_map_r(bauplan_id)
  todo <- character(0)
  if (s1_morph == "MISSING" || identical(morph_tier, "SECONDARY_ORGAN_ONLY")) todo <- c(todo, ck$morph)
  if (!isTRUE(scale_calibrated_mm)) todo <- c(todo, "Recapture images with a physical mm scale bar to enable absolute size comparisons")
  if (s3_pheno == "MISSING") todo <- c(todo, ck$pheno)
  if (s4_geno == "MISSING") {
    todo <- c(todo, "Sequence nextRAD/HybSeq + >=2 biological individuals")
  } else if (isTRUE(single_locus_capped)) {
    todo <- c(todo, "Sequence multi-locus nuclear markers (HybSeq / RADseq) to corroborate single-locus barcode split")
  } else {
    if (!is.finite(g_gdi_e)) todo <- c(todo, "Sequence >=2 distinct biological individuals for two-population BPP gdi")
    if (isTRUE(ref_absent_in_vcf)) todo <- c(todo, sprintf("Sequence missing reference congener %s in nextRAD/HybSeq library", cand_ref_tx))
  }
  if (s5_cyto == "MISSING" || any(ent_pl == 3L)) todo <- c(todo, "Confirm cytotype (2x/3x/4x) via flow cytometry or chromosome squash")
  if (isTRUE(sym_flag_e)) todo <- c(todo, sprintf("Audit sympatric contact zone/hybrid swarm (%s)", ifelse(nzchar(sym_cong_e), sym_cong_e, sym_nov_e)))
  paste(todo, collapse = "; ")
}
