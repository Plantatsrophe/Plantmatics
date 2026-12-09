#!/usr/bin/env python3
"""
Unit, nomenclature, field-character hygiene, warm-R bridge, and 1-vs-N worker
parity tests for Weakley FSUS dichotomous keys and taxon accounts.
"""

from __future__ import annotations

import csv
import json
import os
from pathlib import Path
import re
import sys
import tempfile
import unittest

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.analysis.fsus_botanical_priors import (
    format_fsus_taxon_terminal,
    load_taxonomy_registries,
    map_ecoregions_to_fsus_provinces,
    sort_subnations_floristically,
)
from scripts.analysis.fsus_dichotomous_key_engine import (
    build_taxon_field_profiles,
    render_fsus_indented_key_lines,
)
from scripts.analysis.fsus_key_formatter import (
    build_novel_taxa_fsus_key_section,
    build_step07_run_fsus_key_section,
    collect_species_and_variety_groups,
    main as fsus_cli_main,
    render_fsus_taxon_accounts_lines,
)
from scripts.tests._r_session import rscript_available, run_warm_r_cmd

SKIP_R_COND = os.environ.get("PLANTMATICS_FAST_AUDIT", "").strip() == "1" or not rscript_available()

BANNED_CV_KEY_TOKENS = (
    "ECT", "EFA", "PC1", "PC2", "solidity", "stolon_bridge_score",
    "auriculate_clasping_score", "margin_serration_index",
    "heteroblasty_ect_distance", "blade_cie_l",
)


def _make_synthetic_cohort_rows() -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    specs = [
        ("Packera glabella", "Southeastern_Plains", "NC", 55.0, 72.0, 32.0, 2.2, 28.0, 34, 3.6, 98, 5.6, ""),
        ("Packera millefolium", "Blue_Ridge", "NC", 38.0, 54.0, 26.0, 2.1, 30.0, 22, 4.2, 142, 5.2, ""),
        ("Packera aurea", "Ridge_and_Valley", "VA", 42.0, 44.0, 36.0, 1.2, 58.0, 14, 5.8, 128, 6.1, ""),
        ("Packera obovata", "Interior_Plateau", "TN", 32.0, 38.0, 21.0, 1.8, 22.0, 12, 4.9, 112, 6.2, ""),
        ("Packera obovata", "Ozark_Highlands", "MO", 26.0, 28.0, 23.0, 1.2, 18.0, 9, 4.8, 104, 6.8, "Senecio obovatus var. rotundus"),
        ("Packera anonyma", "Piedmont", "NC", 46.0, 58.0, 13.0, 4.4, 26.0, 38, 4.3, 138, 5.3, ""),
        ("Packera dubia", "Middle_Atlantic_Coastal_Plain", "SC", 39.0, 56.0, 21.0, 2.7, 38.0, 16, 5.2, 102, 5.1, ""),
    ]
    idx = 0
    for sp, reg, st, ht, bl, bw, ar, pet, cap, inv, doy, ph, verb in specs:
        for k in range(10):
            idx += 1
            rows.append({
                "catalogNumber": f"SYN_{idx:04d}",
                "plant_individual_id": "0",
                "species_standardized": sp,
                "scientificName": sp,
                "verbatim_taxon_concept": verb or sp,
                "determiner_tier": "Tier_1_Gold",
                "is_type_specimen": "0",
                "is_calibrated_mm": "1",
                "morph_tier_source": "Basal_Rosette",
                "synthesis_triage_action": "Retain_Confirmed",
                "regional_group": reg,
                "stateProvince": st,
                "plant_height_cm": ht + (k - 4.5) * 1.2,
                "blade_length_mm": bl + (k - 4.5) * 1.8,
                "blade_width_mm": bw + (k - 4.5) * 0.9,
                "aspect_ratio": ar + (k - 4.5) * 0.05,
                "petiole_length_mm": pet + (k - 4.5) * 1.1,
                "petiole_to_blade_ratio": round((pet + k) / max(bl, 1.0), 2),
                "capitula_count": cap + (k % 5),
                "corymb_span_mm": 65.0 + k * 4.0,
                "involucre_height_mm": inv + (k % 3) * 0.2,
                "doy": doy + k * 2,
                "is_active_anthesis": "1",
                "fine_soil_ph": ph + (k % 3) * 0.1,
                "nwpl_indicator_code": "FACU",
                "voucher_ploidy_level": "2x",
            })
    # Add uncalibrated and Cauline_Only_Fallback rows with extreme sentinel values that MUST be masked
    rows.append({
        **rows[0],
        "catalogNumber": "SYN_UNCAL",
        "is_calibrated_mm": "0",
        "blade_length_mm": 9999.0,
        "plant_height_cm": 999.0,
    })
    rows.append({
        **rows[0],
        "catalogNumber": "SYN_CAULINE_ONLY",
        "is_calibrated_mm": "1",
        "morph_tier_source": "Cauline_Only_Fallback",
        "blade_length_mm": 8888.0,
    })
    return rows


class TestFSUSDichotomousKeyEngine(unittest.TestCase):
    """Tests ICN authorship, FSUS indented couplet syntax, CV-jargon ban, and 1-vs-N parity."""

    def test_icn_authorship_autonym_comb_nov_and_nothospecies(self) -> None:
        reg = load_taxonomy_registries(PROJECT_ROOT)
        bmap = reg["backbone"]

        t_sp, syn_sp = format_fsus_taxon_terminal("Packera obovata", backbone_map=bmap)
        self.assertEqual(t_sp, "***Packera obovata*** (Muhl. ex Willd.) W.A. Weber & Á. Löve")
        self.assertIn("*Senecio", syn_sp)

        # ICN Art. 26.1 autonym carries NO author after varietal epithet
        t_aut, _ = format_fsus_taxon_terminal("Packera obovata var. obovata", backbone_map=bmap)
        self.assertEqual(t_aut, "***Packera obovata*** (Muhl. ex Willd.) W.A. Weber & Á. Löve var. ***obovata***")

        # Uncombined historical variety cites basionym author in parentheses + comb. nov. ined.
        t_rot, syn_rot = format_fsus_taxon_terminal(
            "Packera obovata var. rotundata",
            backbone_map=bmap,
            concept_row={
                "basionym_name": "Senecio obovatus var. rotundus Britton",
                "nomenclatural_action_needed": "Requires_Packera_Comb_Nov",
                "taxonomic_verdict": "Recognize_Valid_Variety",
            },
        )
        self.assertEqual(
            t_rot,
            "***Packera obovata*** (Muhl. ex Willd.) W.A. Weber & Á. Löve var. ***rotundata*** (Britton) comb. nov. ined.",
        )
        self.assertEqual(syn_rot, "[= *Senecio obovatus* var. *rotundus* Britton]")

        # Species-basionym varietal transfer uses comb. et stat. nov. ined.
        t_stat, _ = format_fsus_taxon_terminal(
            "Packera anonyma var. smallii",
            backbone_map=bmap,
            concept_row={
                "basionym_name": "Senecio smallii Britton ex Small & Vail",
                "nomenclatural_action_needed": "Requires_Packera_Comb_et_Stat_Nov",
                "taxonomic_verdict": "Recognize_Valid_Variety",
            },
        )
        self.assertIn("(Britton ex Small & Vail) comb. et stat. nov. ined.", t_stat)

        # Full species resurrection promotes epithet to binomial
        t_res, syn_res = format_fsus_taxon_terminal(
            "Packera testtaxon var. alpha",
            concept_row={
                "epithet_key": "alpha",
                "basionym_name": "Senecio alpha Britton",
                "nomenclatural_action_needed": "Requires_Packera_Comb_et_Stat_Nov",
                "taxonomic_verdict": "Resurrect_as_Distinct_Species",
            },
        )
        self.assertEqual(t_res, "***Packera alpha*** (Britton) comb. nov. ined.")
        self.assertEqual(syn_res, "[= *Senecio alpha* Britton]")

        # Nothospecies flush multiplication sign
        t_hyb, _ = format_fsus_taxon_terminal("Packera memmingeri", backbone_map=bmap)
        self.assertEqual(t_hyb, "***Packera*** ×***memmingeri*** (Britton ex Small) Weakley")

        # Physiography (including Erie Drift -> Gl) and floristic state ordering
        provs = map_ecoregions_to_fsus_provinces(["Blue_Ridge", "Piedmont", "Southeastern_Plains", "Ozark_Highlands", "Erie_Drift_Plain"])
        self.assertEqual(provs, ["Cp", "Pd", "Mt", "Oz", "Gl"])
        east, west = sort_subnations_floristically(["TX", "NC", "ME", "ON", "NM"], eastern_scope_only=True)
        self.assertEqual(east, ["ON", "ME", "NC", "TX"])
        self.assertEqual(west, ["NM"])

    def test_fsus_indented_couplets_scale_masking_and_zero_cv_jargon(self) -> None:
        rows = _make_synthetic_cohort_rows()
        audit_rows = [
            {
                "parent_species": "Packera obovata",
                "concept_id": "packera_obovata__rotundata",
                "canonical_concept": "Packera obovata var. rotundata",
                "recommended_packera_var_name": "Packera obovata var. rotundata",
                "nomenclatural_action_needed": "Requires_Packera_Comb_Nov",
                "taxonomic_verdict": "Recognize_Valid_Variety",
            },
            {
                "parent_species": "Packera obovata",
                "concept_id": "packera_obovata__elongata",
                "canonical_concept": "Packera obovata var. elongata",
                "recommended_packera_var_name": "Packera obovata var. elongata",
                "nomenclatural_action_needed": "Requires_Packera_Comb_Nov",
                "taxonomic_verdict": "Retain_in_Synonymy",
            },
        ]
        reg = load_taxonomy_registries(PROJECT_ROOT)
        grouped, meta = collect_species_and_variety_groups(rows, audit_rows, [], reg)
        self.assertIn("Packera obovata var. obovata", grouped)
        self.assertIn("Packera obovata var. rotundata", grouped)

        profiles = build_taxon_field_profiles(grouped, meta, reg, threads=1)
        key_lines = render_fsus_indented_key_lines(profiles)
        acct_lines = render_fsus_taxon_accounts_lines(profiles)
        full_md = "\n".join(key_lines + [""] + acct_lines)

        # Matching unprimed integer couplet numbers (every couplet integer appears exactly twice!)
        nums = [int(m.group(1)) for ln in key_lines if (m := re.match(r"^[ ]*(\d+)  ", ln))]
        self.assertEqual(len(nums), len(key_lines))
        for k in set(nums):
            self.assertEqual(nums.count(k), 2, f"Couplet {k} must appear twice in FSUS indented format")
        self.assertNotRegex(full_md, r"\b\d+'\.?")

        # Zero banned CV variable tokens and zero em/en dashes or double hyphens
        for tok in BANNED_CV_KEY_TOKENS:
            self.assertNotIn(tok, full_md)
        self.assertNotIn("\u2014", full_md)
        self.assertNotIn("\u2013", full_md)
        self.assertNotIn("--", full_md)

        # Uncalibrated (9999) and Cauline_Only_Fallback (8888) sentinels never leak
        self.assertNotIn("9999", full_md)
        self.assertNotIn("8888", full_md)
        self.assertNotIn("999 cm", full_md)

        # Terminal lines carry inline [habitat; provinces: states; flowering] + ... + bold-italic taxon + author
        term_lines = [ln for ln in key_lines if " ... " in ln]
        self.assertEqual(len(term_lines), len(profiles))
        for tln in term_lines:
            self.assertRegex(tln, r"\[.+; .+\] \.\.\. \*\*\*Packera")

        # Synonymy accounts include both homotypic (=) and retained heterotypic (>) entries
        acct_txt = "\n".join(acct_lines)
        self.assertIn("> *Senecio elongatus* Pursh", acct_txt)
        self.assertIn("(OZARK ROUNDLEAF RAGWORT)", acct_txt)

    def test_worker_1_vs_4_bit_exact_determinism_and_cli_modes(self) -> None:
        rows = _make_synthetic_cohort_rows()
        with tempfile.TemporaryDirectory(prefix="fsus_parity_") as td:
            tmp = Path(td)
            tq_csv = tmp / "triage_queue.csv"
            with tq_csv.open("w", encoding="utf-8", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
                w.writeheader()
                w.writerows(rows)

            md_1 = build_step07_run_fsus_key_section(tq_csv, threads=1)
            md_4 = build_step07_run_fsus_key_section(tq_csv, threads=4)
            self.assertTrue(md_1)
            self.assertEqual(md_1, md_4)

            # Test CLI novel mode with sandstone vs calcareous substrate parsing & missing-morph exclusion
            cons_csv = tmp / "consensus.csv"
            vouch_csv = tmp / "vouchers.csv"
            out_nov = tmp / "novel_key.md"
            cons_rows = [
                {
                    "novel_entity_id": "PA_SAND_1",
                    "n_vouchers": "1",
                    "states_counties": "Pennsylvania: Fayette",
                    "target_parent_or_sister": "Packera anonyma",
                    "morph_nearest_taxon": "Packera anonyma",
                    "stream_morphology": "NESTED",
                    "stream_ecology": "DIVERGENT",
                    "recommended_rank": "Recommended_Infraspecific_Variety",
                    "substrate_contrast_note": "lith=Siliciclastic_Consolidated vs Carbonate_Calcareous",
                    "edaphic_z_vs_sister": "2.65",
                    "sympatric_congeners": "Packera obovata",
                },
                {
                    "novel_entity_id": "FRAG_NO_MORPH",
                    "n_vouchers": "1",
                    "states_counties": "North Carolina: Alexander",
                    "target_parent_or_sister": "Packera dubia",
                    "morph_nearest_taxon": "",
                    "stream_morphology": "MISSING",
                    "stream_ecology": "PARTIAL",
                    "recommended_rank": "Provisional_Single_Stream_Pending_Evidence",
                    "substrate_contrast_note": "lith=Felsic_Granitic_Gneiss vs Unconsolidated_Sedimentary",
                    "edaphic_z_vs_sister": "1.75",
                    "sympatric_congeners": "Packera anonyma",
                },
            ]
            with cons_csv.open("w", encoding="utf-8", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(cons_rows[0].keys()))
                w.writeheader()
                w.writerows(cons_rows)
            v_row = {
                **rows[-5],
                "novel_entity_id": "PA_SAND_1",
                "catalogNumber": "NCU_PA1",
                "stateProvince": "PA",
                "regional_group": "Central_Appalachians",
                "capitula_count": "0",
            }
            with vouch_csv.open("w", encoding="utf-8", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(v_row.keys()))
                w.writeheader()
                w.writerow(v_row)

            rc = fsus_cli_main([
                "--mode", "novel",
                "--input-csv", str(tq_csv),
                "--consensus-csv", str(cons_csv),
                "--voucher-csv", str(vouch_csv),
                "--out-md", str(out_nov),
                "-j", "2",
            ])
            self.assertEqual(rc, 0)
            nov_txt = out_nov.read_text(encoding="utf-8")
            self.assertIn("consolidated sandstone and siliciclastic rock ledges (PA: Fayette Co.)", nov_txt)
            self.assertNotIn("heads 0 per corymb", nov_txt)
            self.assertNotIn("; Jul]", nov_txt)
            self.assertIn("var. 1 [PA: Fayette Co.; PA_SAND_1] ined.", nov_txt)
            self.assertIn("var. ***anonyma***", nov_txt)
            self.assertIn("FRAG_NO_MORPH", nov_txt)

            # Verify Monograph Genus Key auto-discovers sibling 01_novel_taxa_evaluation and filters strictly to Option 1 ranks
            mono_root = tmp / "eastern_na_test"
            g2_tables = mono_root / "00_genus_wide" / "02_purified_genus" / "data" / "tables"
            nov_eval = mono_root / "01_novel_taxa_evaluation"
            g2_tables.mkdir(parents=True, exist_ok=True)
            nov_eval.mkdir(parents=True, exist_ok=True)
            (g2_tables / "triage_queue.csv").write_text(tq_csv.read_text(encoding="utf-8"), encoding="utf-8")
            mixed_cons = [
                *cons_rows,
                {
                    "novel_entity_id": "NEW_SP_1",
                    "n_vouchers": "1",
                    "catalog_numbers": "NCU_SP1",
                    "states_counties": "Georgia: Catoosa",
                    "target_parent_or_sister": "Packera dubia",
                    "morph_nearest_taxon": "Packera dubia",
                    "stream_morphology": "DIVERGENT",
                    "stream_ecology": "DIVERGENT",
                    "recommended_rank": "Recommended_New_Species",
                    "substrate_contrast_note": "lith=Carbonate_Calcareous vs Unconsolidated_Sedimentary",
                    "edaphic_z_vs_sister": "3.80",
                    "sympatric_congeners": "Packera anonyma",
                },
                {
                    "novel_entity_id": "INDET_SKIP_1",
                    "n_vouchers": "1",
                    "catalog_numbers": "NCU_IND1",
                    "states_counties": "Virginia: Lee",
                    "target_parent_or_sister": "Packera aurea",
                    "morph_nearest_taxon": "Packera aurea",
                    "stream_morphology": "NESTED",
                    "stream_ecology": "DIVERGENT",
                    "recommended_rank": "Indeterminate_Pending_Sampling",
                    "substrate_contrast_note": "lith=Carbonate_Calcareous vs Siliciclastic_Consolidated",
                    "edaphic_z_vs_sister": "2.40",
                    "sympatric_congeners": "Packera obovata",
                },
            ]
            with (nov_eval / "Novel_Taxa_Consensus_Summary.csv").open("w", encoding="utf-8", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=sorted({k for r in mixed_cons for k in r.keys()}))
                w.writeheader()
                w.writerows(mixed_cons)
            with (nov_eval / "Novel_Taxa_Voucher_Details.csv").open("w", encoding="utf-8", newline="") as fh:
                v2 = {**v_row, "novel_entity_id": "NEW_SP_1", "catalogNumber": "NCU_SP1", "stateProvince": "GA"}
                v3 = {**v_row, "novel_entity_id": "INDET_SKIP_1", "catalogNumber": "NCU_IND1", "stateProvince": "VA"}
                w = csv.DictWriter(fh, fieldnames=list(v_row.keys()))
                w.writeheader()
                w.writerows([v_row, v2, v3])

            from scripts.analysis.fsus_key_formatter import build_monograph_genus_fsus_key_section
            mono_md = build_monograph_genus_fsus_key_section(mono_root, [], [], threads=2)
            self.assertIn("***Packera*** sp. 1 [GA: Catoosa Co.; NEW_SP_1; aff. *Packera dubia*] ined. [Provisional; n=1]", mono_md)
            self.assertIn("***Packera anonyma*** (Alph. Wood) W.A. Weber & Á. Löve var. 1 [PA: Fayette Co.; PA_SAND_1] ined. [Provisional; n=1]", mono_md)
            self.assertIn("***Packera anonyma*** (Alph. Wood) W.A. Weber & Á. Löve var. ***anonyma***", mono_md)
            self.assertNotIn("Z = ", mono_md)
            self.assertNotIn("INDET_SKIP_1", mono_md)
            self.assertNotIn("FRAG_NO_MORPH", mono_md)

    @unittest.skipIf(SKIP_R_COND, "Skipping warm-R FSUS bridge check under fast audit or missing Rscript.")
    def test_warm_r_fsus_key_bridge(self) -> None:
        r_code = r"""
args <- commandArgs(trailingOnly = TRUE)
out_json <- args[1L]
if (!exists("build_validated_varietal_dichotomous_key_md_fsus", mode = "function")) source("scripts/analysis/step07_fsus_key_bridge.R")
df <- data.frame(
  catalogNumber = sprintf("C%02d", 1:24),
  plant_individual_id = 0L,
  species_standardized = "Packera obovata",
  stateProvince = c(rep("NC", 12L), rep("MO", 12L)),
  regional_group = c(rep("Blue_Ridge", 12L), rep("Ozark_Highlands", 12L)),
  is_calibrated_mm = TRUE,
  is_active_anthesis = TRUE,
  doy = c(rep(112, 12L), rep(105, 12L)),
  blade_length_mm = c(seq(30, 52, length.out = 12L), seq(18, 29, length.out = 12L)),
  blade_width_mm = c(seq(14, 24, length.out = 12L), seq(16, 26, length.out = 12L)),
  aspect_ratio = c(rep(2.1, 12L), rep(1.2, 12L)),
  plant_height_cm = c(rep(34, 12L), rep(24, 12L)),
  fine_soil_ph = c(rep(5.8, 12L), rep(6.9, 12L)),
  stringsAsFactors = FALSE
)
aud <- data.frame(
  parent_species = "Packera obovata",
  concept_id = "packera_obovata__rotundata",
  canonical_concept = "Packera obovata var. rotundata",
  recommended_packera_var_name = "Packera obovata var. rotundata",
  nomenclatural_action_needed = "Requires_Packera_Comb_Nov",
  taxonomic_verdict = "Recognize_Valid_Variety",
  stringsAsFactors = FALSE
)
res_l <- list(packera_obovata__rotundata = list(plot_data = list(idx_ss = 1:12, idx_cand = 13:24)))
md_py <- build_validated_varietal_dichotomous_key_md_fsus(df, aud, res_l, "Packera obovata")
md_fb <- .fallback_fsus_varietal_key_r(df, c(rep("Packera obovata var. obovata", 12L), rep("Packera obovata var. rotundata", 12L)),
                                       c("Packera obovata var. obovata", "Packera obovata var. rotundata"), aud, "Packera obovata")
jsonlite::write_json(list(md_py = md_py, md_fb = md_fb), out_json, auto_unbox = TRUE)
"""
        with tempfile.TemporaryDirectory(prefix="fsus_r_bridge_") as td:
            tmp = Path(td)
            rp, oj = tmp / "bridge.R", tmp / "out.json"
            rp.write_text(r_code, encoding="utf-8")
            proc = run_warm_r_cmd(["Rscript", str(rp), str(oj)], stage_key="step07", cwd=PROJECT_ROOT, env={"PLANTMATICS_SKIP_FSUS_SUBPROCESS": "0"}, skip_figures=True)
            self.assertEqual(proc.returncode, 0, f"R bridge failed:\n{proc.stdout}\n{proc.stderr}")
            data = json.loads(oj.read_text(encoding="utf-8"))
            for key in ("md_py", "md_fb"):
                txt = data[key]
                self.assertIn("1  ", txt)
                self.assertNotIn("1'.", txt)
                self.assertIn("var. ***obovata***", txt)
                self.assertIn("var. ***rotundata***", txt)


if __name__ == "__main__":
    unittest.main()
