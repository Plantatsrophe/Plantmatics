#!/usr/bin/env python3
"""Warm-R and Python contract tests for Phase C1 Orphaned-Anomaly & Contact-Zone Swarm Discovery."""

from __future__ import annotations

import json
import sys
import tempfile
import unittest
from pathlib import Path

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from plantmatics.core.db.store.db import ensure_pipeline_run, upsert_rows_generic, upsert_vouchers_records
from plantmatics.figures.shared.regenerate_run_figures import discover_regeneration_targets
from plantmatics.pipeline.campaigns.discover_orphan_and_swarm_demes import run_orphan_and_swarm_discovery
from plantmatics.pipeline.campaigns.step07_phase_c_orchestrator import (
    collect_stage6b_varieties_and_complexes,
    merge_promoted_orphan_demes,
)
from tests._fixtures._r_session import figures_enabled, rscript_available, run_warm_r_cmd
from tests._fixtures._sqlite_test_fixtures import open_cloned_test_db


_R_ORPHAN_SWARM_PROBE = r"""
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)
if (!exists("discover_orphan_and_swarm_demes_r", mode = "function")) source("plantmatics/synthesis/discovery/step07_orphan_swarm_discovery.R")
if (!exists("render_orphan_and_swarm_discovery_png", mode = "function")) source("plantmatics/figures/synth_plates/step07_orphan_swarm_figures.R")
args <- commandArgs(trailingOnly = TRUE)
out_json <- args[1L]; out_png <- args[2L]
skip_figs <- identical(Sys.getenv("PLANTMATICS_SKIP_FIGURES", ""), "1")

set.seed(42L)
mk_ref_sp <- function(sp, n, lat0, lon0, c1, c2, c3) {
  data.frame(
    catalogNumber = sprintf("%s_%02d", gsub("[^A-Za-z]", "", sp), seq_len(n)),
    species_standardized = rep(sp, n),
    taxonomic_treatment_subtype = rep("Confirmed_Species", n),
    decimalLatitude = lat0 + rnorm(n, 0, 0.2),
    decimalLongitude = lon0 + rnorm(n, 0, 0.2),
    PC1 = rnorm(n, c1, 0.45), PC2 = rnorm(n, c2, 0.45), PC3 = rnorm(n, c3, 0.40),
    ECT_PC1 = rnorm(n, c1 * 0.8, 0.40), ECT_PC2 = rnorm(n, c2 * 0.8, 0.40),
    solidity = rnorm(n, 0.82, 0.04), aspect_ratio = rnorm(n, 1.8, 0.15),
    stringsAsFactors = FALSE
  )
}
ref_df <- rbind(
  mk_ref_sp("Packera aurea", 25L, 35.8, -79.2, -4.0, 0.0, 0.0),
  mk_ref_sp("Packera paupercula", 25L, 36.4, -81.6, 4.0, 0.0, 0.0)
)

# Deme 1: De_Novo_Candidate_Endemic (tight, well off parental chord, 4 sheets / 3 gatherings, serpentine)
d_nov <- data.frame(
  catalogNumber = sprintf("NOV_Q_%02d", 1:4),
  species_standardized = rep("Packera paupercula", 4L),
  taxonomic_treatment_subtype = rep("Misidentification_Exclude_Ambiguous", 4L),
  recordedBy = c("Weakley", "Sorrie", "Fuller", "Weakley"),
  recordNumber = c("101", "202", "303", "102"),
  year = c(1998L, 2005L, 2021L, 2023L),
  stateProvince = rep("NC", 4L), county = rep("Clay", 4L),
  decimalLatitude = c(35.020, 35.035, 35.042, 35.055),
  decimalLongitude = c(-83.810, -83.818, -83.825, -83.830),
  epa_level4_code = rep("66d", 4L),
  sgmc_lithology_class = rep("Ultramafic_Serpentine", 4L),
  habitat_text_class = rep("Serpentine_Barren", 4L),
  PC1 = c(0.10, -0.05, 0.08, -0.02),
  PC2 = c(6.40, 6.55, 6.45, 6.50),
  PC3 = c(3.10, 3.00, 3.15, 3.05),
  ECT_PC1 = c(0.05, -0.05, 0.08, -0.02),
  ECT_PC2 = c(5.20, 5.10, 5.25, 5.15),
  solidity = c(0.62, 0.63, 0.61, 0.62),
  aspect_ratio = c(2.90, 2.92, 2.88, 2.91),
  stringsAsFactors = FALSE
)

# Deme 2: Stabilized_Hybridogeneous_Swarm (tight, on 50:50 chord, 4 sheets / 3 gatherings / 18-yr span)
d_stab <- data.frame(
  catalogNumber = sprintf("STAB_H_%02d", 1:4),
  species_standardized = rep("Packera aurea", 4L),
  taxonomic_treatment_subtype = rep("Inbound_Reassignment_Rejected", 4L),
  recordedBy = c("Kowal", "Barkley", "Trock", "Kowal"),
  recordNumber = c("401", "502", "603", "404"),
  year = c(1988L, 1995L, 2004L, 2009L),
  stateProvince = rep("VA", 4L), county = rep("Giles", 4L),
  decimalLatitude = c(37.310, 37.322, 37.335, 37.340),
  decimalLongitude = c(-80.720, -80.730, -80.740, -80.745),
  epa_level4_code = rep("67a", 4L),
  sgmc_lithology_class = rep("Carbonate_Calcareous", 4L),
  habitat_text_class = rep("Calcareous_Glade", 4L),
  PC1 = c(-0.08, 0.05, 0.12, -0.03),
  PC2 = c(0.02, -0.04, 0.06, -0.01),
  PC3 = c(0.05, -0.02, 0.03, 0.00),
  ECT_PC1 = c(-0.05, 0.04, 0.08, -0.02),
  ECT_PC2 = c(0.01, -0.03, 0.04, -0.01),
  solidity = c(0.82, 0.83, 0.81, 0.82),
  aspect_ratio = c(1.80, 1.82, 1.79, 1.81),
  stringsAsFactors = FALSE
)

# Deme 3: Unstabilized_Contact_Hybrid_Swarm (high dispersion on parental chord, 4 sheets / 4 gatherings)
d_unst <- data.frame(
  catalogNumber = sprintf("UNST_H_%02d", 1:4),
  species_standardized = rep("Packera aurea", 4L),
  taxonomic_treatment_subtype = rep("Hybrid_Introgressant", 4L),
  recordedBy = c("CollA", "CollB", "CollC", "CollD"),
  recordNumber = c("701", "702", "703", "704"),
  year = c(2019L, 2020L, 2021L, 2022L),
  stateProvince = rep("TN", 4L), county = rep("Blount", 4L),
  decimalLatitude = c(35.610, 35.620, 35.630, 35.635),
  decimalLongitude = c(-83.910, -83.920, -83.930, -83.935),
  epa_level4_code = rep("67f", 4L),
  sgmc_lithology_class = rep("Siliciclastic_Sandstone_Shale", 4L),
  habitat_text_class = rep("Matrix_Mesic", 4L),
  PC1 = c(-3.2, -0.8, 1.1, 3.0),
  PC2 = c(-2.1, 1.8, -1.6, 2.2),
  PC3 = c(1.9, -1.7, 1.5, -1.8),
  ECT_PC1 = c(-2.5, -0.6, 0.9, 2.4),
  ECT_PC2 = c(-1.6, 1.5, -1.3, 1.7),
  solidity = c(0.55, 0.94, 0.62, 0.91),
  aspect_ratio = c(1.10, 2.75, 1.25, 2.65),
  stringsAsFactors = FALSE
)

# Deme 4: Single-gathering duplicate cluster (3 sheets, SAME recordedBy + recordNumber -> MUST BE EXCLUDED)
d_dup <- data.frame(
  catalogNumber = sprintf("DUP_G_%02d", 1:3),
  species_standardized = rep("Packera aurea", 3L),
  taxonomic_treatment_subtype = rep("Misidentification_Exclude_Ambiguous", 3L),
  recordedBy = rep("SoloCollector", 3L),
  recordNumber = rep("9999", 3L),
  year = rep(2015L, 3L),
  stateProvince = rep("GA", 3L), county = rep("Rabun", 3L),
  decimalLatitude = c(34.880, 34.881, 34.882),
  decimalLongitude = c(-83.410, -83.411, -83.412),
  epa_level4_code = rep("66d", 3L),
  sgmc_lithology_class = rep("Felsic_Granitic_Gneiss", 3L),
  habitat_text_class = rep("Matrix_Mesic", 3L),
  PC1 = c(0.0, 0.1, -0.1), PC2 = c(6.0, 6.1, 5.9), PC3 = c(2.0, 2.1, 1.9),
  ECT_PC1 = c(0.0, 0.1, -0.1), ECT_PC2 = c(4.8, 4.9, 4.7),
  solidity = c(0.65, 0.66, 0.64), aspect_ratio = c(2.5, 2.5, 2.5),
  stringsAsFactors = FALSE
)

quar_df <- rbind(d_nov, d_stab, d_unst, d_dup)
Sys.setenv(PLANTMATICS_MAX_WORKERS = "1")
r1 <- discover_orphan_and_swarm_demes_r(quar_df, ref_df, max_km = 25.0, min_sheets = 3L, min_gatherings = 2L)
Sys.setenv(PLANTMATICS_MAX_WORKERS = "4")
r4 <- discover_orphan_and_swarm_demes_r(quar_df, ref_df, max_km = 25.0, min_sheets = 3L, min_gatherings = 2L)

if (!skip_figs) {
  render_orphan_and_swarm_discovery_png(ref_df, r1$demes_df, r1$vouchers_df, out_png)
}

dem <- r1$demes_df
by_cat <- function(pfx) {
  hit <- which(grepl(pfx, dem$catalog_numbers, fixed = TRUE))
  if (length(hit) == 0L) NULL else as.list(dem[hit[1L], , drop = FALSE])
}
jsonlite::write_json(list(
  n_demes = nrow(dem),
  dup_excluded = !any(grepl("DUP_G_", dem$catalog_numbers, fixed = TRUE)),
  parity_demes = identical(r1$demes_df, r4$demes_df),
  parity_vouchers = identical(r1$vouchers_df, r4$vouchers_df),
  nov = by_cat("NOV_Q_01"),
  stab = by_cat("STAB_H_01"),
  unst = by_cat("UNST_H_01"),
  png_ok = file.exists(out_png) && file.info(out_png)$size > 10000L
), out_json, auto_unbox = TRUE)
"""


class TestStep07OrphanSwarmDiscovery(unittest.TestCase):
    """Contract and 1-vs-4 parity tests for Phase C1 Orphan-Swarm Discovery and Phase C2 handoff."""

    @unittest.skipUnless(rscript_available(), "Rscript unavailable or fast audit active.")
    def test_r_orphan_swarm_classification_1vs4_parity_and_300dpi_png(self) -> None:
        with tempfile.TemporaryDirectory(prefix="phase_c1_r_") as td:
            tmp = Path(td)
            r_p, out_j, out_png = tmp / "probe_c1.R", tmp / "c1_out.json", tmp / "Figure_Orphan_and_Swarm_Discovery.png"
            r_p.write_text(_R_ORPHAN_SWARM_PROBE, encoding="utf-8")
            proc = run_warm_r_cmd(
                ["Rscript", str(r_p), str(out_j), str(out_png)],
                stage_key="step07",
                cwd=PROJECT_ROOT,
                skip_figures=not figures_enabled(),
            )
            self.assertEqual(proc.returncode, 0, f"Phase C1 R probe failed:\n{proc.stdout}\n{proc.stderr}")
            res = json.loads(out_j.read_text(encoding="utf-8"))
            self.assertEqual(int(res["n_demes"]), 3)
            self.assertTrue(bool(res["dup_excluded"]))
            self.assertTrue(bool(res["parity_demes"]) and bool(res["parity_vouchers"]))
            self.assertEqual(res["nov"]["deme_classification"], "De_Novo_Candidate_Endemic")
            self.assertTrue(bool(res["nov"]["promote_to_phase_c2"]))
            self.assertEqual(res["stab"]["deme_classification"], "Stabilized_Hybridogeneous_Swarm")
            self.assertFalse(bool(res["stab"]["promote_to_phase_c2"]))
            self.assertEqual(res["unst"]["deme_classification"], "Unstabilized_Contact_Hybrid_Swarm")
            self.assertFalse(bool(res["unst"]["promote_to_phase_c2"]))
            if figures_enabled():
                self.assertTrue(bool(res["png_ok"]) and out_png.read_bytes().startswith(b"\x89PNG\r\n\x1a\n"))

    def test_python_phase_c_handoff_stage6b_collector_and_figure_target_discovery(self) -> None:
        with tempfile.TemporaryDirectory(prefix="phase_c_py_") as td:
            pdir = Path(td) / "runs" / "eastern_na_test"
            g2 = pdir / "00_genus_wide" / "02_purified_genus"
            (g2 / "outputs" / "reports").mkdir(parents=True, exist_ok=True)
            pd.DataFrame([
                {"species_standardized": "Packera paupercula", "consensus_complex_id": 1, "silhouette_width": 0.45},
                {"species_standardized": "Packera aurea", "consensus_complex_id": 1, "silhouette_width": 0.38},
                {"species_standardized": "Packera obovata", "consensus_complex_id": 1, "silhouette_width": -0.18},
            ]).to_csv(g2 / "outputs" / "reports" / "empirical_taxon_complexes.csv", index=False)

            s6_rep = pdir / "Packera_paupercula" / "06_lineage_diagnosability" / "outputs" / "reports"
            s6_rep.mkdir(parents=True, exist_ok=True)
            pd.DataFrame([
                {"parent_species": "Packera paupercula", "historical_taxon": "Packera paupercula var. appalachiana", "audit_verdict": "Retain_Recognized_Variety"},
                {"parent_species": "Packera paupercula", "historical_taxon": "Packera paupercula var. balsamitae", "audit_verdict": "Retain_in_Synonymy"},
            ]).to_csv(s6_rep / "historical_infraspecific_audit.csv", index=False)
            pd.DataFrame([
                {"catalogNumber": "APP_01", "recommended_taxon": "Packera paupercula var. appalachiana"},
                {"catalogNumber": "APP_02", "recommended_taxon": "Packera paupercula var. appalachiana"},
            ]).to_csv(s6_rep / "curatorial_determination_ledger.csv", index=False)

            s6b_df, comp_df = collect_stage6b_varieties_and_complexes(pdir, g2)
            self.assertEqual(len(comp_df), 3)
            self.assertEqual(set(s6b_df["historical_taxon"]), {"Packera paupercula var. appalachiana"})
            self.assertEqual(set(s6b_df["catalogNumber"]), {"APP_01", "APP_02"})

            orp_dir = pdir / "07_orphan_and_swarm_discovery"
            orp_dir.mkdir(parents=True, exist_ok=True)
            (orp_dir / "orphan_and_swarm_demes.csv").write_text("deme_id,deme_classification\nORPHAN_DEME_01,De_Novo_Candidate_Endemic\n", encoding="utf-8")
            ov_csv = orp_dir / "orphan_and_swarm_vouchers.csv"
            pd.DataFrame([
                {"catalogNumber": "ORPH_1", "deme_id": "ORPHAN_DEME_01", "promote_to_phase_c2": True},
                {"catalogNumber": "SWARM_1", "deme_id": "ORPHAN_DEME_02", "promote_to_phase_c2": False},
            ]).to_csv(ov_csv, index=False)

            master_df = pd.DataFrame([
                {"catalogNumber": "ORPH_1", "species_standardized": "Packera paupercula", "concept_synonymy_status": "Accepted", "is_type_specimen": 1, "type_status": "Isotype"},
                {"catalogNumber": "SWARM_1", "species_standardized": "Packera aurea", "concept_synonymy_status": "Accepted", "is_type_specimen": 0, "type_status": None},
            ])
            merged = merge_promoted_orphan_demes(master_df, ov_csv).set_index("catalogNumber")
            self.assertEqual(merged.loc["ORPH_1", "species_standardized"], "Packera sp. nov.")
            self.assertEqual(merged.loc["ORPH_1", "novel_entity_id"], "ORPHAN_DEME_01")
            self.assertEqual(int(merged.loc["ORPH_1", "is_type_specimen"]), 0)
            self.assertEqual(merged.loc["SWARM_1", "species_standardized"], "Packera aurea")

            nov_dir = pdir / "08_novel_taxa_evaluation"
            nov_dir.mkdir(parents=True, exist_ok=True)
            (nov_dir / "Novel_Taxa_Consensus_Summary.csv").write_text("novel_entity_id\nORPHAN_DEME_01\n", encoding="utf-8")
            tgts = discover_regeneration_targets(parent_dir=pdir)
            self.assertEqual(tgts["orphan_swarm"], [orp_dir.resolve()])
            self.assertEqual(tgts["novel_taxa"], [nov_dir.resolve()])

            # Verify SQLite CTE pushdown loader in run_orphan_and_swarm_discovery handles empty quarantine cleanly
            if rscript_available():
                db_p = Path(td) / "data" / "plantmatics.sqlite"
                conn = open_cloned_test_db(db_p)
                try:
                    upsert_vouchers_records(conn, [{"catalogNumber": "REF_1", "scientificName": "Packera aurea", "species_standardized": "Packera aurea", "determiner_tier": "Tier_1_Gold"}])
                    ensure_pipeline_run(conn, run_id="eastern_na_test/00_genus_wide/02_purified_genus")
                    upsert_rows_generic(conn, "plant_individuals", [{"catalogNumber": "REF_1", "plant_individual_id": 0}], ("catalogNumber", "plant_individual_id"))
                finally:
                    conn.close()
                (g2 / "data" / "tables").mkdir(parents=True, exist_ok=True)
                pd.DataFrame([{"catalogNumber": "REF_1", "species_standardized": "Packera aurea", "taxonomic_treatment_subtype": "Confirmed_Species"}]).to_csv(g2 / "data" / "tables" / "triage_queue.csv", index=False)
                m1 = run_orphan_and_swarm_discovery(parent_dir=pdir, source_run=str(g2), out_dir=Path(td) / "o1", db_path=db_p, workspace_root=PROJECT_ROOT, threads=1)
                m4 = run_orphan_and_swarm_discovery(parent_dir=pdir, source_run=str(g2), out_dir=Path(td) / "o4", db_path=db_p, workspace_root=PROJECT_ROOT, threads=4)
                self.assertEqual((m1["n_demes_discovered"], m4["n_demes_discovered"]), (0, 0))

    def test_wave_b2_joint_stage345_barrier_before_stage6(self) -> None:
        from types import SimpleNamespace
        from plantmatics.pipeline.campaigns.step07_monograph_wave_scheduler import execute_flattened_wave_b2

        order: list[str] = []

        def _fake_batch(ws, tag, cmds, args, statuses, env):
            for lbl, rid, _ in cmds:
                order.append(lbl)
                statuses[rid] = "ok"
            return 0

        def _fake_sp_cmds(run_script, sp, pref, disc, args, t_sub, **kw):
            return [
                ("Stage_2_Complex_Triage", f"{pref}02", ["echo", "2"]),
                ("Stage_3_Intraspecific_Clean", f"{pref}03", ["echo", "3"]),
                ("Stage_4_Spatial_Thin_Field_Audit", f"{pref}04", ["echo", "4"]),
                ("Stage_5_Monographer_Gold_Audit", f"{pref}05", ["echo", "5"]),
                ("Stage_6_Lineage_Diagnosability", f"{pref}06", ["echo", "6"]),
            ]

        statuses: dict[str, str] = {}
        with tempfile.TemporaryDirectory() as td:
            rc = execute_flattened_wave_b2(
                ws=Path(td), run_script=Path(td) / "run_pipeline.sh", parent_run_id="p_test",
                g1_eff="g1", g2="g2", qualifying=[("Packera dubia", 40)],
                args=SimpleNamespace(threads=4, summarize_only=False, force=False),
                eff_threads=4, sp_jobs=2, statuses=statuses,
                slugify_fn=lambda s: s.replace(" ", "_"),
                species_cmds_fn=_fake_sp_cmds, run_batch_fn=_fake_batch,
                ledger_arg=None,
            )
        self.assertEqual(rc, 0)
        idx6 = order.index("Stage_6_Lineage_Diagnosability")
        for mid in ("Stage_3_Intraspecific_Clean", "Stage_4_Spatial_Thin_Field_Audit", "Stage_5_Monographer_Gold_Audit"):
            self.assertLess(order.index(mid), idx6)


if __name__ == "__main__":
    unittest.main()
