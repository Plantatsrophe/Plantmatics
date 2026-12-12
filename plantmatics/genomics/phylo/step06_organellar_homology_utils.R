# ==============================================================================
# Module: plantmatics/genomics/phylo/step06_organellar_homology_utils.R
# Project: Plantmatics | Affiliation: UNC-Chapel Hill Herbarium (NCU)
# Purpose: Length-stratified, N-gap-invariant homologous organellar scoring
#   (whole-plastome vs. short-spacer separation, pairwise base identity across
#   jointly called windows, focal-panel representation, and conspecific margin).
# ==============================================================================

if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)

.empty_organellar_placement_df_v2 <- function() {
  data.frame(
    genetic_sample_id = character(0), locus = character(0), best_match_taxon = character(0),
    best_ref_header = character(0), ref_source_file = character(0), ref_panel_tier = character(0),
    n_shared_11mers = integer(0), kmer_containment = numeric(0), kmer_jaccard = numeric(0),
    homologous_identity = numeric(0), homologous_overlap_bp = integer(0),
    focal_in_ref_panel = integer(0), delta_over_conspecific = numeric(0),
    containment_gate_pass = integer(0), stringsAsFactors = FALSE
  )
}

.canon_org_key_r <- function(x) {
  s <- tolower(trimws(gsub("[[:space:]]+", " ", gsub("_+", " ", ifelse(is.na(x), "", as.character(x))))))
  s <- ifelse(s == "packera millefolia", "packera millefolium", s)
  s <- ifelse(s %in% c("packera memmingeri", "packera x memmingeri", "packera xmemmingeri"), "packera xmemmingeri", s)
  ifelse(s %in% c("packera tomentosa", "senecio tomentosus", "packera dubia"), "packera dubia", s)
}

.homologous_window_identity_r <- function(q_seq, r_seq, k_anchor = 15L) {
  # Extract contiguous called ACGT blocks from query and compare jointly called bases via anchor offsets
  m_pos <- gregexpr("[ACGT]{45,}", q_seq)[[1L]]
  if (length(m_pos) == 0L || m_pos[1L] < 0L) {
    return(list(identity = NA_real_, overlap_bp = 0L))
  }
  m_len <- attr(m_pos, "match.length")
  ord_b <- order(-m_len)
  if (length(ord_b) > 80L) ord_b <- ord_b[seq_len(80L)]
  blocks <- vapply(ord_b, function(i) substr(q_seq, m_pos[i], m_pos[i] + m_len[i] - 1L), character(1L))
  rc_r <- .revcomp_seq(r_seq)
  r_len <- nchar(r_seq)
  if (r_len < 45L) return(list(identity = NA_real_, overlap_bp = 0L))
  # Build lightweight anchor position index on reference using 15-mer stride-7 seeds
  idx_ref <- function(seq_s) {
    ns <- nchar(seq_s)
    if (ns < k_anchor) return(new.env(hash = TRUE, parent = emptyenv()))
    st <- seq.int(1L, ns - k_anchor + 1L, by = 7L)
    km <- substring(seq_s, st, st + k_anchor - 1L)
    ok <- !grepl("[^ACGT]", km)
    env <- new.env(hash = TRUE, parent = emptyenv())
    for (ii in which(ok)) {
      key <- km[ii]
      if (!exists(key, envir = env, inherits = FALSE)) assign(key, st[ii], envir = env)
    }
    env
  }
  e_fwd <- idx_ref(r_seq); e_rev <- idx_ref(rc_r)
  n_match <- 0L; n_called <- 0L
  for (blk in blocks) {
    bl <- nchar(blk)
    if (bl < 45L) next
    probe_pts <- unique(pmax(1L, pmin(bl - k_anchor + 1L, as.integer(round(seq(1, bl - k_anchor + 1L, length.out = min(7L, max(2L, bl %/% 40L))))))))
    best_hit <- NULL
    for (strand_i in 1:2) {
      env_u <- if (strand_i == 1L) e_fwd else e_rev
      seq_u <- if (strand_i == 1L) r_seq else rc_r
      for (pp in probe_pts) {
        ak <- substr(blk, pp, pp + k_anchor - 1L)
        if (exists(ak, envir = env_u, inherits = FALSE)) {
          r_st <- get(ak, envir = env_u, inherits = FALSE) - pp + 1L
          r_en <- r_st + bl - 1L
          if (r_st >= 1L && r_en <= r_len) {
            r_sub <- substr(seq_u, r_st, r_en)
            q_ch <- strsplit(blk, "", fixed = TRUE)[[1L]]
            r_ch <- strsplit(r_sub, "", fixed = TRUE)[[1L]]
            joint <- (q_ch %in% c("A", "C", "G", "T")) & (r_ch %in% c("A", "C", "G", "T"))
            nj <- sum(joint)
            if (nj >= 30L) {
              nm <- sum(q_ch[joint] == r_ch[joint])
              if ((nm / nj) >= 0.85) {
                best_hit <- c(nm, nj)
                break
              }
            }
          }
        }
      }
      if (!is.null(best_hit)) break
    }
    if (!is.null(best_hit)) {
      n_match <- n_match + as.integer(best_hit[1L])
      n_called <- n_called + as.integer(best_hit[2L])
    }
  }
  if (n_called == 0L) return(list(identity = NA_real_, overlap_bp = 0L))
  list(identity = n_match / n_called, overlap_bp = as.integer(n_called))
}

score_organellar_homologous_pool_r <- function(
  qdf,
  refs,
  r_km,
  sp_locus,
  sample_ids,
  sample_sp_map,
  min_c = 0.80,
  min_sh = 80L,
  use_par = TRUE
) {
  n_s <- length(sample_ids)
  r_len <- vapply(r_km, length, integer(1L))
  valid_r <- which(r_len > 0L)
  if (length(valid_r) == 0L || nrow(qdf) == 0L) return(list())

  r_acgt_len <- nchar(gsub("[^ACGT]", "", refs$seq))
  is_whole_r <- (sp_locus == "plastid") & (r_acgt_len >= 20000L)
  has_whole_pool <- any(is_whole_r[valid_r])
  has_short_pool <- any(!is_whole_r[valid_r])
  bal_pat <- "^(AC.{3}GT|GT.{3}AC|TG.{3}CA|CA.{3}TG)"
  r_sk <- lapply(seq_along(r_km), function(ri) if (r_len[ri] > 6000L) r_km[[ri]][grepl(bal_pat, r_km[[ri]])] else r_km[[ri]])
  r_sk_len <- vapply(r_sk, length, integer(1L))

  has_fm <- requireNamespace("fastmatch", quietly = TRUE)
  cnt_in <- if (has_fm) function(q, r) sum(fastmatch::fmatch(q, r, nomatch = 0L) > 0L) else function(q, r) sum(match(q, r, nomatch = 0L) > 0L)
  if (has_fm) {
    for (ri in valid_r) {
      if (r_len[ri] >= 3L) fastmatch::fmatch("", r_km[[ri]], nomatch = 0L)
      if (r_sk_len[ri] >= 3L) fastmatch::fmatch("", r_sk[[ri]], nomatch = 0L)
    }
  }
  ref_canons <- .canon_org_key_r(refs$taxon)

  eval_q <- function(qi) {
    sid <- sub("\\|.*$", "", sub("[[:space:]].*$", "", qdf$header[qi]))
    if (n_s > 0L && !(sid %in% sample_ids)) return(NULL)
    q_raw <- qdf$seq[qi]
    q_acgt <- nchar(gsub("[^ACGT]", "", q_raw))
    qf <- .kmers_11(q_raw); qr <- .kmers_11(.revcomp_seq(q_raw))
    q_len <- length(qf); if (q_len < 3L) return(NULL)

    # Separate whole-plastome pool (>=20 kb) from short Sanger spacers (<20 kb)
    if (sp_locus == "plastid" && has_whole_pool && has_short_pool) {
      if (q_acgt >= 2000L) {
        pool_r <- valid_r[is_whole_r[valid_r]]; tier_lbl <- "whole_plastome"
      } else {
        pool_r <- valid_r[!is_whole_r[valid_r]]; tier_lbl <- "short_spacer"
      }
    } else if (sp_locus == "plastid" && has_whole_pool) {
      pool_r <- valid_r; tier_lbl <- "whole_plastome"
    } else {
      pool_r <- valid_r; tier_lbl <- if (sp_locus == "plastid") "short_spacer" else sp_locus
    }
    if (length(pool_r) == 0L) return(NULL)

    use_q_sk <- q_len > 6000L
    qf_u <- if (use_q_sk) qf[grepl(bal_pat, qf)] else qf
    qr_u <- if (use_q_sk) qr[grepl(bal_pat, qr)] else qr
    q_eff <- length(qf_u)
    if (q_eff < 3L) { qf_u <- qf; qr_u <- qr; q_eff <- q_len; use_q_sk <- FALSE }

    focal_sp <- if (sid %in% names(sample_sp_map)) as.character(sample_sp_map[[sid]]) else ""
    focal_k <- .canon_org_key_r(focal_sp)
    foc_in_panel <- as.integer(nzchar(focal_k) && (focal_k %in% ref_canons[pool_r]))

    # Score homologous overlap normalized by min(q_eff, rl) to eliminate length dominance
    cand_ri <- integer(0); cand_sh <- integer(0); cand_ct <- numeric(0); cand_jc <- numeric(0); cand_sc <- numeric(0)
    for (ri in pool_r) {
      rk <- if (use_q_sk && r_len[ri] > 6000L) r_sk[[ri]] else r_km[[ri]]
      rl <- if (use_q_sk && r_len[ri] > 6000L) r_sk_len[ri] else r_len[ri]
      if (rl < 3L) next
      sh <- max(cnt_in(qf_u, rk), cnt_in(qr_u, rk))
      if (sh < 3L) next
      denom <- min(q_eff, rl)
      cont <- sh / max(1.0, as.numeric(denom))
      if (cont < 0.05) next
      jac <- sh / max(1.0, as.numeric(q_eff + rl - sh))
      cand_ri <- c(cand_ri, ri); cand_sh <- c(cand_sh, as.integer(sh))
      cand_ct <- c(cand_ct, cont); cand_jc <- c(cand_jc, jac); cand_sc <- c(cand_sc, cont + 1e-4 * jac)
    }
    if (length(cand_ri) == 0L) return(NULL)
    ord_c <- order(-cand_sc, -cand_sh, refs$taxon[cand_ri])
    top_pos <- ord_c[1L]
    best_ri <- cand_ri[top_pos]; best_sh <- cand_sh[top_pos]; best_ct <- cand_ct[top_pos]; best_jc <- cand_jc[top_pos]
    hom_id <- best_ct; hom_ov <- as.integer(min(q_acgt, r_acgt_len[best_ri]))
    delta_cons <- NA_real_

    # For long plastome/locus queries (>=1000 bp), refine top candidates with N-gap-invariant pairwise base identity
    if (q_acgt >= 1000L) {
      eval_set <- unique(c(ord_c[seq_len(min(5L, length(ord_c)))], if (foc_in_panel == 1L) which(ref_canons[cand_ri] == focal_k)[seq_len(min(2L, sum(ref_canons[cand_ri] == focal_k)))] else integer(0)))
      min_req_ov <- max(300L, min(5000L, as.integer(round(0.10 * q_acgt))))
      best_w_id <- -1.0; best_w_ov <- 0L; best_w_pos <- top_pos; cons_w_id <- NA_real_
      for (pos in eval_set) {
        ri_p <- cand_ri[pos]
        hw <- .homologous_window_identity_r(q_raw, refs$seq[ri_p])
        if (is.finite(hw$identity) && hw$overlap_bp >= min_req_ov) {
          if (foc_in_panel == 1L && ref_canons[ri_p] == focal_k) {
            cons_w_id <- if (is.finite(cons_w_id)) max(cons_w_id, hw$identity) else hw$identity
          }
          if (hw$identity > best_w_id + 1e-6 || (abs(hw$identity - best_w_id) <= 1e-6 && hw$overlap_bp > best_w_ov)) {
            best_w_id <- hw$identity; best_w_ov <- hw$overlap_bp; best_w_pos <- pos
          }
        }
      }
      if (best_w_id >= 0.0) {
        best_ri <- cand_ri[best_w_pos]; best_sh <- cand_sh[best_w_pos]; best_ct <- cand_ct[best_w_pos]; best_jc <- cand_jc[best_w_pos]
        hom_id <- best_w_id; hom_ov <- as.integer(best_w_ov)
        if (is.finite(cons_w_id)) delta_cons <- round(best_w_id - cons_w_id, 5)
      } else {
        hom_id <- NA_real_; hom_ov <- 0L
      }
      id_ok <- is.finite(hom_id) && (hom_id >= 0.990) && (hom_ov >= min_req_ov)
      margin_ok <- (foc_in_panel == 0L) || (ref_canons[best_ri] == focal_k) || (is.finite(delta_cons) && delta_cons >= 0.003)
      gate_pass <- as.integer(is.finite(best_ct) && best_ct >= min_c && as.integer(best_sh) >= min_sh && id_ok && margin_ok)
    } else {
      if (foc_in_panel == 1L) {
        cons_idx <- which(ref_canons[cand_ri] == focal_k)
        if (length(cons_idx) > 0L) delta_cons <- round(best_ct - max(cand_ct[cons_idx]), 5)
      }
      gate_pass <- as.integer(is.finite(best_ct) && best_ct >= min_c && as.integer(best_sh) >= min_sh)
    }

    data.frame(
      genetic_sample_id = sid, locus = sp_locus, best_match_taxon = refs$taxon[best_ri],
      best_ref_header = refs$header[best_ri], ref_source_file = refs$ref_source[best_ri],
      ref_panel_tier = tier_lbl, n_shared_11mers = as.integer(best_sh),
      kmer_containment = round(best_ct, 4), kmer_jaccard = round(best_jc, 4),
      homologous_identity = if (is.finite(hom_id)) round(hom_id, 5) else NA_real_,
      homologous_overlap_bp = as.integer(hom_ov), focal_in_ref_panel = as.integer(foc_in_panel),
      delta_over_conspecific = if (is.finite(delta_cons)) delta_cons else NA_real_,
      containment_gate_pass = as.integer(gate_pass), stringsAsFactors = FALSE
    )
  }

  nw_q <- if (use_par && nrow(qdf) >= 8L) resolve_plantmatics_workers(64L, nrow(qdf)) else 1L
  Filter(Negate(is.null), if (nw_q > 1L) plantmatics_par_lapply(seq_len(nrow(qdf)), eval_q, mc.cores = nw_q) else lapply(seq_len(nrow(qdf)), eval_q))
}
