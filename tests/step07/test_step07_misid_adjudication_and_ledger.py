#!/usr/bin/env python3
"""Contract and 1-vs-4 parity tests for Step 07 calibrated MisID adjudication and two-wave monograph reassignment."""

from __future__ import annotations

import contextlib
import json
import sys
import tempfile
import unittest
from pathlib import Path
from typing import Dict

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from plantmatics.core.db.store.db import get_db_connection, populate_run_active_cohort, upsert_vouchers_records
from tests._fixtures._r_session import rscript_available, run_warm_r_cmd
from tests._fixtures._sqlite_test_fixtures import open_cloned_test_db


def _run_r_json(code: str, *, stage_key: str = "step07") -> Dict[str, object]:
    """Execute a warm R script that prints one JSON line prefixed with RESULT_JSON:."""
    full_r = f"suppressPackageStartupMessages({{ library(jsonlite) }})\n{code}\n"
    res = run_warm_r_cmd(["Rscript", "-e", full_r], stage_key=stage_key, cwd=PROJECT_ROOT, skip_figures=True)
    if res.returncode != 0:
        raise AssertionError(f"Rscript failed ({res.returncode}):\nSTDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}")
    for line in reversed(res.stdout.splitlines()):
        if line.startswith("RESULT_JSON:"):
            return json.loads(line[len("RESULT_JSON:"):])
    raise AssertionError(f"Missing RESULT_JSON in R stdout:\n{res.stdout}\nSTDERR:\n{res.stderr}")


class TestStep07MisidAdjudicationAndLedger(unittest.TestCase):
    """Contract tests for Step 07 two-tier MisID adjudication, whole-sheet mount guard, and two-wave monograph ledger."""

    @unittest.skipUnless(rscript_available(), "Rscript unavailable or fast Python-only audit mode active.")
    def test_step07_two_tier_misid_adjudication_and_all_guards(self) -> None:
        res = _run_r_json(
            """
            n <- 25L
            df <- data.frame(
              catalogNumber = c(
                "BRZ_MULTI", "SLV_LOW", "SLV_HIGH", "INC_LOW", "INC_HIGH",
                "OPEN_NOVEL", "TYPE_LOCK", "GOLD_OVRD", "OOR_BRZ", "OOR_MATCH",
                "INB_REJ", "DEME_A1", "DEME_A2", "DEME_A3", "DEME_A4",
                "SING_C1", "SING_C2", "SING_C3", "SING_C4",
                "GOLD_ANC1", "GOLD_ANC2", "MIXED_SHT", "MIXED_SHT", "CONC_SHT", "CONC_SHT"
              ),
              plant_individual_id = c(rep(0L, 21L), 1L, 2L, 1L, 2L),
              species_standardized = rep("Packera aurea", n),
              recordedBy = c(rep("J. Smith", 11L), "A. Alpha", "B. Beta", "C. Gamma", "A. Alpha",
                             rep("Solo Collector", 4L), "D. Trock", "D. Trock", rep("M. Mount", 4L)),
              regional_group = rep("Piedmont", n),
              stringsAsFactors = FALSE
            )
            tier_v <- c("Tier_3_Bronze", "Tier_2_Silver", "Tier_2_Silver", "Tier_3_Bronze", "Tier_3_Bronze",
                        "Tier_3_Bronze", "Tier_1_Gold", "Tier_1_Gold", "Tier_3_Bronze", "Tier_3_Bronze",
                        "Reassigned_Passive", rep("Tier_3_Bronze", 8L), "Tier_1_Gold", "Tier_1_Gold", rep("Tier_3_Bronze", 4L))
            is_tp <- c(rep(FALSE, 6L), TRUE, rep(FALSE, 18L))
            is_inb <- c(rep(FALSE, 10L), TRUE, rep(FALSE, 14L))
            lat_v <- c(rep(35.9, 8L), 43.0, 43.0, 35.9, rep(36.0, 4L), rep(37.5, 4L), 35.9, 35.8, rep(35.9, 4L))
            lon_v <- c(rep(-79.0, 8L), -72.0, -72.0, -79.0, rep(-79.1, 4L), rep(-80.5, 4L), -79.0, -79.1, rep(-79.0, 4L))
            mv <- list(
              sp_all_vec = df$species_standardized, cat_sheet_vec = df$catalogNumber, tier_dv = tier_v,
              is_type_dv = is_tp, is_reass_in_dv = is_inb,
              usda_stat_dv = c(rep("in_range", 8L), "out_of_range", "out_of_range", rep("in_range", 15L)),
              self_neff_dv = rep(40.0, n), anchor_all = (tier_v == "Tier_1_Gold"),
              rec_by_dv = df$recordedBy, id_by_dv = rep("", n), ph_num_all = rep(6.0, n),
              retains_non_foliar_dv = c(rep(FALSE, 11L), rep(TRUE, 8L), rep(FALSE, 6L)),
              has_geno_dv = rep(FALSE, n), geno_pred_dv = rep(NA_character_, n), geno_tier_dv = rep(NA_character_, n),
              bf_pf_dv = c(10.5, 10.0, 18.0, 12.0, 28.0, 35.0, 500.0, 48.0, 5.0, 0.4, 1.5, rep(14.0, 8L), rep(0.5, 6L)),
              p_pf_given_dv = c(0.04, 0.08, 0.03, 0.03, 0.01, 0.02, 0.001, 0.01, 0.04, 0.72, 0.20, rep(0.04, 8L), rep(0.90, 6L)),
              cda_given_p_dv = rep(0.10, n),
              core_cap_dv = c(1L, 1L, 1L, 1L, 1L, 0L, 1L, 1L, 1L, 1L, 0L, rep(1L, 8L), rep(0L, 6L)),
              n_obs_blk_dv = c(3L, 3L, 3L, 1L, 1L, 3L, 4L, 3L, 3L, 3L, 3L, rep(3L, 8L), rep(3L, 6L)),
              n_conc_blk_dv = c(2L, 2L, 2L, 1L, 1L, 2L, 4L, 2L, 2L, 2L, 1L, rep(2L, 8L), rep(0L, 6L)),
              conformal_set_dv = c(rep("Packera anonyma", 5L), "NONE", rep("Packera anonyma", 19L)),
              rf_given_p_dv = rep(0.50, n),
              pf_hgb_tx_dv = rep("Packera anonyma", n), pf_hgb_p_dv = c(0.90, 0.85, 0.92, 0.88, 0.95, 0.85, 0.99, 0.94, 0.84, 0.28, 0.60, rep(0.88, 8L), rep(0.10, 6L)),
              pf_lda_tx_dv = rep("Packera anonyma", n), pf_lda_p_dv = c(0.88, 0.85, 0.91, 0.88, 0.95, 0.85, 0.99, 0.93, 0.84, 0.28, 0.60, rep(0.88, 8L), rep(0.10, 6L)),
              multiramet_consistent_dv = c(rep(TRUE, 21L), FALSE, FALSE, TRUE, TRUE),
              sheet_idx_list = split(seq_len(n), df$catalogNumber),
              orig_cda_pred_v = rep("Packera anonyma", n), orig_has_obs_morph_v = rep(TRUE, n)
            )
            bg_ctx <- list(
              lat_vec_geo = lat_v, lon_vec_geo = lon_v, active_taxa = c("Packera aurea", "Packera anonyma"),
              has_geo_data = FALSE, taxon_states = list(), taxon_lat_range = list(), taxon_lon_range = list(),
              taxon_ll_pts = list(), state_vec_geo = rep("", n), has_geo_i = rep(FALSE, n), has_st_i = rep(FALSE, n)
            )
            mctx <- build_step07_misid_adjudication_context(df, mv, bg_ctx, is_intra = FALSE)
            run_row <- function(idx, sd2 = 22.0, sdf = 6.0, sym_d2 = 3.0, min_cd2 = 3.0) {
              r <- eval_step07_misid_adjudication_row(
                i = idx, mv = mv, bg_ctx = bg_ctx, misid_ctx = mctx, is_intra = FALSE,
                given_sp = "Packera aurea", det_t = tier_v[idx], morph_sp = "Packera anonyma",
                cda_prob = 0.90, eff_cda_prob = 0.90, cda_marg = 0.50,
                rf_sp = "Packera anonyma", rf_prob = 0.55, edaph_z = 1.0, has_obs_edaph_i = FALSE,
                min_cong_tx_i = "Packera anonyma", min_cong_d2_i = min_cd2, osr_df_i = 6.0,
                sym_tx_i = "Packera anonyma", sym_bf_i = mv$bf_pf_dv[idx], sym_pp_i = 0.90, sym_d2_i = sym_d2, sym_in_95_i = TRUE,
                self_d2_eff = sd2, self_df_i = sdf, is_type_specimen_i = is_tp[idx],
                is_extralimital_st = (mv$usda_stat_dv[idx] == "out_of_range"), is_sensu_stricto_locked_i = FALSE,
                exs_supports_given = FALSE, exs_supports_alt = FALSE, geno_supports_given = FALSE,
                sec_organ_supports_given = FALSE, vestiture_supports_given = FALSE,
                any_non_outline_supports_alt = TRUE, ok_bas_m_i = TRUE
              )
              if (r$inbound_rejected) "Inbound_Reassignment_Rejected"
              else if (r$pf_reassign_pass) "Misidentification_Reassign"
              else if (isTRUE(r$gold_audit_conflict)) "Audit_Only_Gold_Conflict"
              else if (r$ambiguous_exclude_pass) "Misidentification_Exclude_Ambiguous"
              else "Protected"
            }
            mv_g1 <- mv; mv_g1$has_geno_dv[8L] <- TRUE; mv_g1$geno_pred_dv[8L] <- "Packera anonyma"; mv_g1$geno_tier_dv[8L] <- "G1_Direct_Voucher"; mv_g1$geno_prob_dv <- rep(0.95, n)
            r_g1 <- eval_step07_misid_adjudication_row(i = 8L, mv = mv_g1, bg_ctx = bg_ctx, misid_ctx = mctx, is_intra = FALSE, given_sp = "Packera aurea", det_t = "Tier_1_Gold", morph_sp = "Packera anonyma", cda_prob = 0.90, eff_cda_prob = 0.90, cda_marg = 0.50, rf_sp = "Packera anonyma", rf_prob = 0.55, edaph_z = 1.0, has_obs_edaph_i = FALSE, min_cong_tx_i = "Packera anonyma", min_cong_d2_i = 3.0, osr_df_i = 6.0, sym_tx_i = "Packera anonyma", sym_bf_i = 48.0, sym_pp_i = 0.90, sym_d2_i = 3.0, sym_in_95_i = TRUE, self_d2_eff = 22.0, self_df_i = 6.0, is_type_specimen_i = FALSE, is_extralimital_st = FALSE, is_sensu_stricto_locked_i = FALSE, exs_supports_given = FALSE, exs_supports_alt = FALSE, geno_supports_given = FALSE, sec_organ_supports_given = FALSE, vestiture_supports_given = FALSE, any_non_outline_supports_alt = TRUE, ok_bas_m_i = TRUE)
            mv_lo <- mv; mv_lo$bf_pf_dv[1L] <- 9.5
            r_lo <- eval_step07_misid_adjudication_row(i = 1L, mv = mv_lo, bg_ctx = bg_ctx, misid_ctx = mctx, is_intra = FALSE, given_sp = "Packera aurea", det_t = "Tier_3_Bronze", morph_sp = "Packera anonyma", cda_prob = 0.90, eff_cda_prob = 0.90, cda_marg = 0.50, rf_sp = "Packera anonyma", rf_prob = 0.55, edaph_z = 1.0, has_obs_edaph_i = FALSE, min_cong_tx_i = "Packera anonyma", min_cong_d2_i = 3.0, osr_df_i = 6.0, sym_tx_i = "Packera anonyma", sym_bf_i = 9.5, sym_pp_i = 0.90, sym_d2_i = 3.0, sym_in_95_i = TRUE, self_d2_eff = 22.0, self_df_i = 6.0, is_type_specimen_i = FALSE, is_extralimital_st = FALSE, is_sensu_stricto_locked_i = FALSE, exs_supports_given = FALSE, exs_supports_alt = FALSE, geno_supports_given = FALSE, sec_organ_supports_given = FALSE, vestiture_supports_given = FALSE, any_non_outline_supports_alt = TRUE, ok_bas_m_i = TRUE)
            r_inb_ok <- eval_step07_misid_adjudication_row(i = 11L, mv = mv, bg_ctx = bg_ctx, misid_ctx = mctx, is_intra = FALSE, given_sp = "Packera aurea", det_t = "Reassigned_Passive", morph_sp = "Packera aurea", cda_prob = 0.88, eff_cda_prob = 0.88, cda_marg = 0.50, rf_sp = "Packera aurea", rf_prob = 0.80, edaph_z = 0.5, has_obs_edaph_i = FALSE, min_cong_tx_i = "Packera anonyma", min_cong_d2_i = 25.0, osr_df_i = 6.0, sym_tx_i = "Packera anonyma", sym_bf_i = 0.3, sym_pp_i = 0.12, sym_d2_i = 25.0, sym_in_95_i = FALSE, self_d2_eff = 2.5, self_df_i = 6.0, is_type_specimen_i = FALSE, is_extralimital_st = FALSE, is_sensu_stricto_locked_i = FALSE, exs_supports_given = FALSE, exs_supports_alt = FALSE, geno_supports_given = FALSE, sec_organ_supports_given = FALSE, vestiture_supports_given = FALSE, any_non_outline_supports_alt = FALSE, ok_bas_m_i = TRUE)
            out <- list(
              brz_multi = run_row(1L), brz_low_bf = if (r_lo$pf_reassign_pass) "Misidentification_Reassign" else "Protected",
              slv_low = run_row(2L), slv_high = run_row(3L),
              inc_low = run_row(4L, sd2 = 12.0, sdf = 2.0, sym_d2 = 1.5),
              inc_high = run_row(5L, sd2 = 14.0, sdf = 2.0, sym_d2 = 1.2),
              open_novel = run_row(6L, sd2 = 35.0, sdf = 6.0, sym_d2 = 30.0, min_cd2 = 30.0),
              type_lock = run_row(7L), gold_ovrd = run_row(8L),
              gold_g1_contra = if (r_g1$pf_reassign_pass) "Misidentification_Reassign" else "Protected",
              oor_brz = run_row(9L),
              oor_match = run_row(10L, sd2 = 3.0),
              inb_rej = run_row(11L, sd2 = 30.0, sym_d2 = 25.0, min_cd2 = 25.0),
              inb_center_ok = !isTRUE(r_inb_ok$inbound_rejected) && !isTRUE(r_inb_ok$open_set_novelty_locked),
              deme_shield = run_row(12L), single_coll = run_row(16L)
            )
            st_c <- rep("Confirmed_Species", n); rc_t <- rep("Packera aurea", n)
            tr_s <- rep("Confirmed_Species", n); tr_b <- rep("Valid_Species_Concept", n)
            tr_s[23L] <- "Misidentification_Reassign"; rc_t[23L] <- "Packera anonyma"
            tr_s[24:25] <- "Misidentification_Reassign"; rc_t[24:25] <- "Packera anonyma"
            cl_ctx <- list(sp_clean_vec = df$species_standardized, t1_pure_all = rep(TRUE, n))
            mg <- apply_step07_mixed_mount_whole_sheet_guard(
              df, mv, cl_ctx, st_c, rc_t, rep("LOW", n), rep("Confirm", n), rep("", n),
              tr_b, tr_s, rep(FALSE, n), rep(NA_character_, n), rep(NA_character_, n)
            )
            mv_mk <- mv; mv_mk$orig_cda_pred_v[22:23] <- c("Morphotype_K1", "Morphotype_K2")
            tr_mk <- rep("Confirmed_Species", n); rc_mk <- rep("Packera aurea", n)
            mg_mk <- apply_step07_mixed_mount_whole_sheet_guard(
              df, mv_mk, cl_ctx, st_c, rc_mk, rep("LOW", n), rep("Confirm", n), rep("", n),
              tr_b, tr_mk, rep(FALSE, n), rep(NA_character_, n), rep(NA_character_, n)
            )
            out$mixed_sub <- mg$treat_sub[22:23]; out$conc_sub <- mg$treat_sub[24:25]; out$morph_k_sub <- mg_mk$treat_sub[22:23]
            cat("RESULT_JSON:", toJSON(out, auto_unbox = TRUE), "\\n", sep = "")
            """,
            stage_key="step07",
        )
        for k, exp in (
            ("brz_multi", "Misidentification_Reassign"), ("brz_low_bf", "Protected"), ("slv_low", "Protected"), ("slv_high", "Misidentification_Reassign"),
            ("inc_low", "Misidentification_Exclude_Ambiguous"), ("inc_high", "Misidentification_Reassign"), ("open_novel", "Protected"),
            ("type_lock", "Protected"), ("gold_ovrd", "Audit_Only_Gold_Conflict"), ("gold_g1_contra", "Misidentification_Reassign"), ("oor_brz", "Misidentification_Reassign"),
            ("oor_match", "Protected"), ("inb_rej", "Inbound_Reassignment_Rejected"), ("deme_shield", "Protected"), ("single_coll", "Misidentification_Reassign"),
        ):
            self.assertEqual(res[k], exp, f"Mismatch on {k}")
        self.assertTrue(bool(res["inb_center_ok"]))
        self.assertEqual(res["mixed_sub"], ["Mixed_Herbarium_Mount_Quarantine", "Mixed_Herbarium_Mount_Quarantine"])
        self.assertEqual(res["conc_sub"], ["Misidentification_Reassign", "Misidentification_Reassign"])
        self.assertEqual(res["morph_k_sub"], ["Confirmed_Species", "Confirmed_Species"])

    def test_two_wave_ledger_pingpong_eviction_tierA_protection_and_1vs4_parity(self) -> None:
        from plantmatics.pipeline.campaigns.step07_focal_stage_runners import build_six_stage_commands
        from plantmatics.pipeline.campaigns.step07_monograph_reassignment_utils import (
            build_monograph_reassignment_ledger,
            inject_passive_reassigned_vouchers,
            resolve_triage_evictions,
        )

        with tempfile.TemporaryDirectory() as tmp:
            ws = Path(tmp).resolve()
            db_path = ws / "data" / "plantmatics.sqlite"
            with contextlib.closing(open_cloned_test_db(db_path)) as conn:
                upsert_vouchers_records(conn, [
                    {"catalogNumber": "C_LOWCDA", "scientificName": "Packera aurea", "species_standardized": "Packera aurea", "determiner_tier": "Tier_3_Bronze", "institutionCode": "NCU"},
                    {"catalogNumber": "C_PING", "scientificName": "Packera aurea", "species_standardized": "Packera aurea", "determiner_tier": "Tier_3_Bronze", "institutionCode": "NCU"},
                    {"catalogNumber": "C_MIXED", "scientificName": "Packera aurea", "species_standardized": "Packera aurea", "determiner_tier": "Tier_3_Bronze", "institutionCode": "NCU"},
                    {"catalogNumber": "C_AMBIG", "scientificName": "Packera aurea", "species_standardized": "Packera aurea", "determiner_tier": "Tier_3_Bronze", "institutionCode": "NCU"},
                    {"catalogNumber": "C_NATIVE", "scientificName": "Packera dubia", "species_standardized": "Packera dubia", "determiner_tier": "Tier_1_Gold", "institutionCode": "NCU"},
                ])

            g1_dir = ws / "runs" / "mono_1/00_genus_wide/01_raw_discovery" / "data" / "tables"
            g1_dir.mkdir(parents=True, exist_ok=True)
            pd.DataFrame([
                {"catalogNumber": "C_LOWCDA", "plant_individual_id": 0, "species_standardized": "Packera aurea", "recommended_determination": "Packera dubia", "taxonomic_treatment_subtype": "Misidentification_Reassign", "cda_posterior_prob": 0.65, "bf_prior_free_vs_given": 14.2, "p_prior_free_target": 0.89, "n_concordant_organ_blocks": 2, "multiramet_sheet_consistent": "TRUE"},
                {"catalogNumber": "C_PING", "plant_individual_id": 0, "species_standardized": "Packera aurea", "recommended_determination": "Packera dubia", "taxonomic_treatment_subtype": "Misidentification_Reassign", "cda_posterior_prob": 0.91, "bf_prior_free_vs_given": 18.0, "p_prior_free_target": 0.91, "n_concordant_organ_blocks": 2, "multiramet_sheet_consistent": "TRUE"},
                {"catalogNumber": "C_MIXED", "plant_individual_id": 1, "species_standardized": "Packera aurea", "recommended_determination": "Packera aurea", "taxonomic_treatment_subtype": "Mixed_Herbarium_Mount_Quarantine", "cda_posterior_prob": 0.50, "bf_prior_free_vs_given": 1.0, "p_prior_free_target": 0.50, "n_concordant_organ_blocks": 1, "multiramet_sheet_consistent": "FALSE"},
                {"catalogNumber": "C_MIXED", "plant_individual_id": 2, "species_standardized": "Packera aurea", "recommended_determination": "Packera dubia", "taxonomic_treatment_subtype": "Confirmed_Species", "cda_posterior_prob": 0.50, "bf_prior_free_vs_given": 1.0, "p_prior_free_target": 0.50, "n_concordant_organ_blocks": 1, "multiramet_sheet_consistent": "FALSE"},
                {"catalogNumber": "C_AMBIG", "plant_individual_id": 0, "species_standardized": "Packera aurea", "recommended_determination": "Packera aurea", "taxonomic_treatment_subtype": "Misidentification_Exclude_Ambiguous", "cda_posterior_prob": 0.52, "bf_prior_free_vs_given": 3.0, "p_prior_free_target": 0.52, "n_concordant_organ_blocks": 2, "multiramet_sheet_consistent": "TRUE"},
            ]).to_csv(g1_dir / "triage_queue.csv", index=False)

            b1_dir = ws / "runs" / "mono_1/Packera_dubia/02_complex_triage" / "data" / "tables"
            b1_dir.mkdir(parents=True, exist_ok=True)
            pd.DataFrame([
                {"catalogNumber": "C_LOWCDA", "plant_individual_id": 0, "species_standardized": "Packera dubia", "determiner_tier": "Reassigned_Passive", "is_reassigned_inbound": "TRUE", "recommended_determination": "Packera dubia", "taxonomic_treatment_subtype": "Confirmed_Species"},
                {"catalogNumber": "C_PING", "plant_individual_id": 0, "species_standardized": "Packera dubia", "determiner_tier": "Reassigned_Passive", "is_reassigned_inbound": "TRUE", "recommended_determination": "Packera aurea", "taxonomic_treatment_subtype": "Inbound_Reassignment_Rejected"},
            ]).to_csv(b1_dir / "triage_queue.csv", index=False)

            ev_cats, _, rej_inb, _, _ = resolve_triage_evictions(
                triage_source_raw="mono_1/00_genus_wide/01_raw_discovery",
                run_dir=ws / "runs" / "mono_1/Packera_aurea/03_intraspecific_clean",
                root_data=ws / "data", target_db_path=str(db_path), non_demo_pf=True,
            )
            self.assertEqual(ev_cats, {"C_LOWCDA", "C_PING", "C_MIXED", "C_AMBIG"})
            self.assertIn("C_MIXED", rej_inb)

            l1_csv, rows1 = build_monograph_reassignment_ledger(ws=ws, source_runs=["mono_1/00_genus_wide/01_raw_discovery", "mono_1/Packera_dubia/02_complex_triage"], ledger_csv=ws / "runs" / "mono_1" / "ledger_1.csv", db_path=db_path, wave_label="Wave_B1_Barrier", max_workers=1)
            l4_csv, _ = build_monograph_reassignment_ledger(ws=ws, source_runs=["mono_1/00_genus_wide/01_raw_discovery", "mono_1/Packera_dubia/02_complex_triage"], ledger_csv=ws / "runs" / "mono_1" / "ledger_4.csv", db_path=db_path, wave_label="Wave_B1_Barrier", max_workers=4)
            self.assertEqual(l1_csv.read_text(encoding="utf-8"), l4_csv.read_text(encoding="utf-8"))
            by_cat = {r["catalogNumber"]: r for r in rows1}
            self.assertEqual((by_cat["C_LOWCDA"]["ledger_status"], by_cat["C_PING"]["ledger_status"]), ("Verified_Inbound", "Rejected_Cycle_or_OSR"))
            self.assertTrue("C_MIXED" not in by_cat and "C_AMBIG" not in by_cat)

            df_dub = pd.DataFrame([{"catalogNumber": "C_NATIVE", "species_standardized": "Packera dubia", "determiner_tier": "Tier_1_Gold", "authority_weight": 3.0}])
            merged, n_inb, inb_set = inject_passive_reassigned_vouchers(df_dub, focal_taxon="Packera dubia", reassigned_from=str(l1_csv), db_path=db_path, workspace_root=ws)
            self.assertEqual((n_inb, inb_set), (1, {"C_LOWCDA"}))
            inb_row = merged.set_index("catalogNumber").loc["C_LOWCDA"]
            self.assertEqual((inb_row["determiner_tier"], inb_row["original_portal_taxon"], int(inb_row["is_reassigned_inbound"])), ("Reassigned_Passive", "Packera aurea", 1))
            self.assertAlmostEqual(float(inb_row["authority_weight"]), 0.0, places=6)

            with contextlib.closing(get_db_connection(db_path=db_path, init_schema=False)) as conn:
                populate_run_active_cohort(conn, run_id="mono_1/Packera_dubia/03_intraspecific_clean", voucher_rows=merged.to_dict(orient="records"), clear_existing=True)
                v_row = conn.execute("SELECT species_standardized, determiner_tier FROM vouchers WHERE catalogNumber = 'C_LOWCDA';").fetchone()
                c_row = conn.execute("SELECT species_standardized, determiner_tier, original_portal_taxon, is_reassigned_inbound FROM run_active_cohort WHERE run_id = 'mono_1/Packera_dubia/03_intraspecific_clean' AND catalogNumber = 'C_LOWCDA';").fetchone()
            self.assertEqual((v_row[0], v_row[1]), ("Packera aurea", "Tier_3_Bronze"))
            self.assertEqual((c_row[0], c_row[1], c_row[2], c_row[3]), ("Packera dubia", "Reassigned_Passive", "Packera aurea", 1))

            stages = build_six_stage_commands(run_script=PROJECT_ROOT / "run_pipeline.sh", focal_taxon="Packera dubia", prefix="mono_1/Packera_dubia/", discovery_run_id="mono_1/00_genus_wide/01_raw_discovery", skip_discovery=True, reassigned_from=str(l1_csv), extra_triage_sources=("mono_1/00_genus_wide/01_raw_discovery", "mono_1/00_genus_wide/02_purified_genus"))
            cmd3 = dict((lbl, cmd) for lbl, _, cmd in stages)["Stage_3_Intraspecific_Clean"]
            ts_val = cmd3[cmd3.index("--triage-source") + 1]
            self.assertTrue(all(x in ts_val for x in ("01_raw_discovery", "02_purified_genus", "02_complex_triage")) and "--reassigned-from" in cmd3)

    @unittest.skipUnless(rscript_available(), "Rscript unavailable or fast Python-only audit mode active.")
    def test_eight_pillar_misid_overhaul_contracts(self) -> None:
        from plantmatics.pipeline.campaigns.recruit_and_map_delimited_taxa import _sync_triage_queue_and_tier_b
        from plantmatics.pipeline.campaigns.step07_monograph_reassignment_utils import (
            apply_wave_b1_ledger_evictions,
            build_monograph_reassignment_ledger,
        )

        res = _run_r_json(
            """
            source("plantmatics/core/r_bridge/db_r_step03_qc_fetch.R")
            source("plantmatics/morphometrics/efa_ect/fourier_parallel_utils.R")
            source("plantmatics/morphometrics/authority/auth_misid_capture_utils.R")
            source("plantmatics/synthesis/triage/step07_postprocess_guards_utils.R")
            source("plantmatics/synthesis/triage/07_triage_dashboard_synthesis.R")

            # Pillar 5 + BRIT528688 bipinnatisect rescue & USCH0013077 tiny-basal scrap guard
            qc_df <- data.frame(
              shape_id = c("VSC0060870_dissected_leaf_1", "MILL_dissected_leaf_1", "NORM_leaf_1", "BRIT528688_p0_leaf3"),
              lateral_lobe_count = c(0L, 6L, 0L, 11L), area_mm2 = c(9601.7, 1150.0, 900.0, 428.0),
              blade_length_mm = c(207.3, 62.0, 35.0, 78.0), solidity = c(0.82, 0.45, 0.88, 0.33),
              sinus_indentation_ratio = c(0.20, 0.95, 0.30, 1.00), bilateral_dice = c(0.80, 0.65, 0.85, 0.49), si_a = c(0.10, 0.22, 0.12, 0.32),
              enclosed_void_frac = c(0.1568, 0.01, 0.0, 0.0),
              ect_qc_pass = c(1L, 1L, 1L, 1L), efa_qc_pass = c(0L, 1L, 1L, 0L),
              qc_flag_reason = c("ENCLOSED_INTERLOBE_VOID", "PASS", "PASS", "DEGRADED_OR_TATTERED_BLADE;UNILATERAL_ASYMMETRY_OR_TEAR"),
              stringsAsFactors = FALSE
            )
            qc_keep <- evaluate_step03_lm3_efa_qc(qc_df, allow_multi_component_ect = FALSE)
            scrap_df <- data.frame(
              catalogNumber = rep("USCH_SCRAP", 3L), plant_individual_id = rep(0L, 3L), leaf_zone = c("basal", "basal", "cauline"),
              area_mm2 = c(55.7, 142.1, 1272.2), blade_length_mm = c(9.4, 16.4, 64.2), is_calibrated_mm = rep(TRUE, 3L),
              solidity = c(0.54, 0.65, 0.63), aspect_ratio = c(1.45, 2.32, 2.41), A1 = c(-1.2, -1.3, -1.1), D1 = c(0.4, 0.5, 0.3),
              stringsAsFactors = FALSE
            )
            scrap_otu <- aggregate_step03_otu_medians_fast(scrap_df, c("A1", "D1"), c("A1", "D1"))

            # Pillar 4: Weighted organ blocks include foliar vestiture and resist noisy dilution
            set.seed(7L)
            n_b <- 40L
            ob_df <- data.frame(
              species_standardized = c(rep("Packera dubia", 20L), rep("Packera anonyma", 20L)),
              vest_white_wool_frac = c(rnorm(20L, 0.78, 0.05), rnorm(20L, 0.06, 0.03)),
              coral_vestiture_score = c(rnorm(20L, 2.8, 0.2), rnorm(20L, 0.3, 0.15)),
              solidity = c(rnorm(20L, 0.90, 0.02), rnorm(20L, 0.55, 0.04)),
              aspect_ratio = rnorm(n_b, 2.0, 0.5), lamina_curvature = rnorm(n_b, 0.0, 0.5),
              base_angle_deg = rnorm(n_b, 90.0, 15.0), apex_angle_deg = rnorm(n_b, 60.0, 15.0),
              stringsAsFactors = FALSE
            )
            ob_df$vest_white_wool_frac[1L] <- 0.04; ob_df$coral_vestiture_score[1L] <- 0.25; ob_df$solidity[1L] <- 0.52
            ob <- compute_organ_block_concordance_r(
              ob_df, active_idx = seq_len(n_b), y_a = ob_df$species_standardized, w_a = rep(1.0, n_b),
              g_levels = c("Packera dubia", "Packera anonyma"), grp_chr = ob_df$species_standardized,
              target_tx_vec = rep("Packera anonyma", n_b)
            )

            # Pillars 1, 2, 3, 4b: Full Step 07 matrix check (WVHP ramet non-erasure, GA discordant backdoor block, Tier_1b lock, Gold BF>=25)
            n_t <- 27L
            sp_v <- c(rep("Packera paupercula", 10L), rep("Packera aurea", 10L), rep("Packera paupercula", 3L), "Packera dubia", "Packera dubia", "Packera crawfordii", "Packera crawfordii")
            cats <- c(sprintf("PAUP_%02d", 1:10), sprintf("AUR_%02d", 1:10), rep("WVHP_MULTI", 3L), "NCU_AUTH12", "GA_DISCORD", "GA_CRAW_AMB", "GA_CRAW_CORE")
            pids <- c(rep(0L, 20L), 0L, 1L, 3L, 0L, 0L, 0L, 0L)
            tiers <- c(rep("Tier_1_Gold", 20L), rep("Tier_3_Bronze", 3L), "Tier_1b_Author_Hypothesis", "Tier_3_Bronze", "Tier_3_Bronze", "Tier_3_Bronze")
            tiers[1L] <- "Tier_1_Gold"
            tdf <- data.frame(
              catalogNumber = cats, plant_individual_id = pids, species_standardized = sp_v, species_raw = sp_v,
              determiner_tier = tiers, morph_tier_source = rep("Basal_Rosette", n_t), basal_leaf_count = rep(3L, n_t),
              is_type_specimen = rep(FALSE, n_t), decimalLatitude = rep(39.0, n_t), decimalLongitude = rep(-79.6, n_t),
              stateProvince = rep("West Virginia", n_t), county = rep("Preston", n_t), recordedBy = sprintf("Coll_%d", seq_len(n_t)),
              cda_predicted_taxon = c(rep("Packera paupercula", 10L), rep("Packera aurea", 10L), rep("Packera aurea", 3L), "Packera anonyma", "Packera anonyma", "Packera anonyma", "Packera anonyma"),
              cda_posterior_prob = c(rep(0.95, 20L), 0.82, 0.78, 0.98, 0.72, 0.74, 0.76, 0.58),
              pf_hgb_predicted_taxon = c(rep("Packera paupercula", 10L), rep("Packera aurea", 10L), rep("Packera aurea", 3L), "Packera anonyma", "Packera paupercula", "Packera paupercula", "Packera paupercula"),
              pf_hgb_posterior_prob = c(rep(0.95, 20L), 0.80, 0.75, 0.97, 0.78, 0.45, 0.50, 0.52),
              pf_lda_predicted_taxon = c(rep("Packera paupercula", 10L), rep("Packera aurea", 10L), rep("Packera aurea", 3L), "Packera anonyma", "Packera anonyma", "Packera anonyma", "Packera anonyma"),
              pf_lda_posterior_prob = c(rep(0.95, 20L), 0.82, 0.76, 0.99, 0.75, 0.35, 0.80, 0.90),
              bf_prior_free_vs_given = c(rep(0.1, 20L), 2.5, 1.8, 131.8, 12.5, 8.4, 22.0, 24.3),
              cda_sympatric_bf_vs_given = c(rep(0.1, 20L), 2.5, 1.8, 131.8, 12.5, 8.4, 22.0, 24.3),
              cda_sympatric_best_taxon = c(rep("Packera aurea", 10L), rep("Packera paupercula", 10L), rep("Packera aurea", 3L), "Packera anonyma", "Packera anonyma", "Packera anonyma", "Packera anonyma"),
              cda_sympatric_posterior_prob = c(rep(0.05, 20L), 0.71, 0.64, 0.99, 0.92, 0.89, 0.96, 0.96),
              p_prior_free_given = c(rep(0.95, 20L), 0.25, 0.30, 0.007, 0.07, 0.11, 0.02, 0.025),
              self_morph_mahal_d2 = c(rep(4.0, 20L), 32.0, 34.0, 56.0, 62.0, 60.0, 65.0, 33.6),
              self_morph_df = rep(48L, n_t), self_morph_neff = rep(60.0, n_t),
              self_morph_can_d2 = c(rep(1.0, 20L), 6.0, 6.5, 18.0, 14.0, 9.0, 16.0, 5.0),
              target_congener_can_d2 = c(rep(20.0, 20L), 4.0, 4.5, 1.8, 2.2, 2.5, 2.0, 3.0),
              target_congener_gold_d2 = c(rep(80.0, 20L), 28.0, 30.0, 35.0, 40.0, 42.0, 38.0, 23.4),
              num_canonical_axes = rep(3L, n_t),
              congener_core_capture = c(rep(0L, 20L), 0L, 0L, 1L, 1L, 1L, 1L, 0L),
              n_observed_organ_blocks = rep(4L, n_t),
              n_concordant_organ_blocks = c(rep(0L, 20L), 1L, 1L, 3L, 2L, 1L, 1L, 3L),
              is_typical_morphotype = c(rep(TRUE, 20L), TRUE, TRUE, FALSE, FALSE, FALSE, FALSE, TRUE),
              type_morph_concordance = c(rep(0.95, 20L), 0.0, 0.0, 0.0, 0.05, 0.10, 0.01, 0.21),
              multiramet_sheet_consistent = rep(TRUE, n_t),
              morphometric_outlier_flag = c(rep(FALSE, 20L), FALSE, FALSE, TRUE, TRUE, TRUE, TRUE, FALSE),
              rf_predicted_taxon = c(rep(NA_character_, 26L), "Packera crawfordii"),
              rf_predicted_prob = c(rep(NA_real_, 26L), 0.53), edaphic_z_score = c(rep(NA_real_, 26L), 0.65),
              stringsAsFactors = FALSE
            )
            # Also make PAUP_01 a Tier_1_Gold with BF=28 & HGB==LDA -> Audit_Only_Gold_Conflict
            tdf$cda_predicted_taxon[1L] <- "Packera aurea"; tdf$pf_hgb_predicted_taxon[1L] <- "Packera aurea"; tdf$pf_lda_predicted_taxon[1L] <- "Packera aurea"
            tdf$bf_prior_free_vs_given[1L] <- 28.0; tdf$cda_sympatric_bf_vs_given[1L] <- 28.0; tdf$p_prior_free_given[1L] <- 0.03
            tdf$self_morph_mahal_d2[1L] <- 62.0; tdf$self_morph_can_d2[1L] <- 16.0; tdf$target_congener_can_d2[1L] <- 1.5; tdf$target_congener_gold_d2[1L] <- 32.0
            tdf$congener_core_capture[1L] <- 1L; tdf$n_concordant_organ_blocks[1L] <- 2L; tdf$is_typical_morphotype[1L] <- FALSE; tdf$type_morph_concordance[1L] <- 0.02
            res_t <- apply_taxonomic_decision_matrix(tdf, intraspecific_mode = FALSE, opts = list(demo = TRUE))
            out <- list(
              qc_keep = as.logical(qc_keep), scrap_blc = as.integer(scrap_otu$basal_leaf_count[1L]), ob_conc_1 = as.integer(ob$n_concordant_organ_blocks[1L]),
              wvhp_subs = as.character(res_t$taxonomic_treatment_subtype[res_t$catalogNumber == "WVHP_MULTI"]), wvhp_recs = as.character(res_t$recommended_determination[res_t$catalogNumber == "WVHP_MULTI"]),
              auth12_sub = as.character(res_t$taxonomic_treatment_subtype[res_t$catalogNumber == "NCU_AUTH12"][1L]), ga_disc_sub = as.character(res_t$taxonomic_treatment_subtype[res_t$catalogNumber == "GA_DISCORD"][1L]),
              ga_craw_sub = as.character(res_t$taxonomic_treatment_subtype[res_t$catalogNumber == "GA_CRAW_AMB"][1L]), ga_core_sub = as.character(res_t$taxonomic_treatment_subtype[res_t$catalogNumber == "GA_CRAW_CORE"][1L]),
              gold28_sub = as.character(res_t$taxonomic_treatment_subtype[res_t$catalogNumber == "PAUP_01"][1L])
            )
            cat("RESULT_JSON:", toJSON(out, auto_unbox = TRUE), "\\n", sep = "")
            """,
            stage_key="step07",
        )
        self.assertEqual(res["qc_keep"], [False, True, True, True])
        self.assertEqual(int(res["scrap_blc"]), 0)
        self.assertGreaterEqual(int(res["ob_conc_1"]), 2)
        self.assertEqual(res["wvhp_subs"], ["Misidentification_Reassign"] * 3)
        self.assertEqual(res["wvhp_recs"], ["Packera aurea"] * 3)
        self.assertNotEqual(res["auth12_sub"], "Misidentification_Reassign")
        self.assertNotEqual(res["ga_disc_sub"], "Misidentification_Reassign")
        self.assertEqual(res["ga_craw_sub"], "Misidentification_Exclude_Ambiguous")
        self.assertEqual(res["ga_core_sub"], "Confirmed_Species")
        self.assertEqual(res["gold28_sub"], "Audit_Only_Gold_Conflict")

        # Pillars 3b, 6, 7: Author ledger lock, Wave B1 eviction propagation, and idempotent Stage 9 sync
        with tempfile.TemporaryDirectory() as tmp:
            ws = Path(tmp).resolve()
            pdir = ws / "runs" / "m_run"
            g1 = pdir / "00_genus_wide" / "01_raw_discovery" / "data" / "tables"
            g2 = pdir / "00_genus_wide" / "02_purified_genus" / "data" / "tables"
            b1 = pdir / "Packera_paupercula" / "02_complex_triage" / "data" / "tables"
            for d in (g1, g2, b1):
                d.mkdir(parents=True, exist_ok=True)
            pd.DataFrame([
                {"catalogNumber": "AUTH_SHEET", "plant_individual_id": 0, "species_standardized": "Packera dubia", "determiner_tier": "Tier_1b_Author_Hypothesis", "recommended_determination": "Packera anonyma", "taxonomic_treatment_subtype": "Misidentification_Reassign", "bf_prior_free_vs_given": 18.0, "multiramet_sheet_consistent": "TRUE"},
                {"catalogNumber": "WVHP_0409", "plant_individual_id": 0, "species_standardized": "Packera paupercula", "determiner_tier": "Tier_3_Bronze", "recommended_determination": "Packera aurea", "taxonomic_treatment_subtype": "Misidentification_Reassign", "bf_prior_free_vs_given": 131.8, "multiramet_sheet_consistent": "TRUE"},
            ]).to_csv(b1 / "triage_queue.csv", index=False)
            led_p, lrows = build_monograph_reassignment_ledger(ws=ws, source_runs=["m_run/Packera_paupercula/02_complex_triage"], ledger_csv=pdir / "00_genus_wide" / "monograph_reassignment_ledger.csv", wave_label="Wave_B1")
            by_c = {r["catalogNumber"]: r for r in lrows}
            self.assertEqual(by_c["AUTH_SHEET"]["ledger_status"], "Audit_Only_Author_Conflict")
            self.assertEqual(by_c["WVHP_0409"]["ledger_status"], "Active_Reassigned")
            pur_df = pd.DataFrame([
                {"catalogNumber": "WVHP_0409", "plant_individual_id": 0, "species_standardized": "Packera paupercula", "recommended_determination": "Stale_Var", "followup_annotation_tier": "High_Confidence_Annotation_Reassign", "taxonomic_treatment_subtype": "Confirmed_Species"},
                {"catalogNumber": "NOV_1", "plant_individual_id": 0, "species_standardized": "Packera sp. nov.", "recommended_determination": "Packera sp. nov.", "followup_annotation_tier": "", "taxonomic_treatment_subtype": "Confirmed_Species"},
            ])
            pur_df.to_csv(g2 / "triage_queue.csv", index=False)
            ev_df = apply_wave_b1_ledger_evictions(pur_df, pdir)
            self.assertEqual(ev_df.set_index("catalogNumber").loc["WVHP_0409", "species_standardized"], "Packera aurea")
            self.assertEqual(ev_df.set_index("catalogNumber").loc["NOV_1", "species_standardized"], "Packera sp. nov.")
            _sync_triage_queue_and_tier_b(source_run_dir=pdir / "00_genus_wide" / "02_purified_genus", queue_rows=[], db_path=None, run_id="r9", sync_tier_b_db=False)
            healed = pd.read_csv(g2 / "triage_queue.csv").set_index("catalogNumber")
            self.assertEqual(healed.loc["WVHP_0409", "recommended_determination"], "Packera paupercula")
            self.assertTrue(pd.isna(healed.loc["WVHP_0409", "followup_annotation_tier"]) or str(healed.loc["WVHP_0409", "followup_annotation_tier"]).strip() == "")


if __name__ == "__main__":
    unittest.main()
