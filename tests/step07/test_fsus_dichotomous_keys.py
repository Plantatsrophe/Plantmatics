#!/usr/bin/env python3
"""
Unit, two-tier FSUS structure, multi-entry routing, Stage 6 trait translation,
sporophytic 2n cytology, MD/TXT/TSV graph isomorphism, warm-R bridge, and 1-vs-N
worker parity tests for Weakley FSUS dichotomous keys and taxon accounts.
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

from plantmatics.publication.keys.fsus_botanical_priors import (
    format_fsus_abbreviated_key_terminal,
    format_fsus_taxon_terminal,
    load_taxonomy_registries,
    map_ecoregions_to_fsus_provinces,
    sort_subnations_floristically,
)
from plantmatics.publication.keys.fsus_complex_novel_keys import _novel_entity_habitat_and_foliar_priors
from plantmatics.publication.keys.fsus_dichotomous_key_engine import (
    build_fsus_key_graph,
    build_taxon_field_profiles,
    render_fsus_indented_key_lines,
)
from plantmatics.publication.keys.fsus_export_renderers import render_fsus_taxon_accounts_lines
from plantmatics.publication.keys.fsus_key_formatter import (
    build_monograph_genus_fsus_key_section,
    build_stage6_infraspecific_fsus_key_md,
    build_step07_run_fsus_key_section,
    collect_two_tier_species_and_varieties,
    main as fsus_cli_main,
)
from tests._fixtures._r_session import rscript_available, run_warm_r_cmd

SKIP_R_COND = os.environ.get("PLANTMATICS_FAST_AUDIT", "").strip() == "1" or not rscript_available()

BANNED_CV_KEY_TOKENS = (
    "ECT", "EFA", "PC1", "PC2", "solidity", "stolon_bridge_score",
    "auriculate_clasping_score", "margin_serration_index",
    "heteroblasty_ect_distance", "blade_cie_l", "vest_wool_whiteness_idx",
)


def _make_synthetic_cohort_rows() -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    specs = [
        ("Packera glabella", "Southeastern_Plains", "NC", 55.0, 72.0, 32.0, 2.2, 28.0, 34, 3.6, 98, 5.6, ""),
        ("Packera millefolium", "Blue_Ridge", "NC", 38.0, 24.0, 14.0, 1.7, 30.0, 22, 4.2, 142, 5.2, ""),
        ("Packera memmingeri", "Blue_Ridge", "NC", 41.0, 48.0, 22.0, 2.2, 28.0, 28, 4.4, 136, 5.3, ""),
        ("Packera aurea", "Ridge_and_Valley", "VA", 42.0, 44.0, 36.0, 1.2, 58.0, 14, 5.8, 128, 6.1, ""),
        ("Packera pseudaurea", "Interior_River_Valleys", "MO", 45.0, 52.0, 24.0, 2.2, 48.0, 16, 6.2, 134, 6.6, ""),
        ("Packera obovata", "Interior_Plateau", "TN", 32.0, 38.0, 21.0, 1.8, 22.0, 12, 5.4, 112, 6.2, ""),
        ("Packera obovata", "Ozark_Highlands", "MO", 26.0, 28.0, 23.0, 1.2, 18.0, 9, 5.3, 104, 6.8, "Senecio obovatus var. rotundus"),
        ("Packera anonyma", "Piedmont", "NC", 46.0, 58.0, 13.0, 4.4, 26.0, 38, 4.3, 138, 5.3, ""),
        ("Packera dubia", "Middle_Atlantic_Coastal_Plain", "SC", 39.0, 56.0, 21.0, 2.7, 38.0, 16, 5.8, 102, 5.1, ""),
        ("Packera paupercula", "Blue_Ridge", "VA", 30.0, 34.0, 11.0, 3.1, 20.0, 11, 5.5, 132, 6.0, ""),
        ("Packera plattensis", "Ozark_Highlands", "MO", 35.0, 44.0, 18.0, 2.4, 26.0, 15, 5.6, 125, 6.5, ""),
        ("Packera cymbalaria", "Boreal_Cordillera", "NL", 12.0, 19.0, 14.0, 1.4, 14.0, 2, 6.8, 178, 7.1, ""),
    ]
    idx = 0
    for sp, reg, st, ht, bl, bw, ar, pet, cap, inv, doy, ph, verb in specs:
        n_rep = 1 if sp == "Packera memmingeri" else 10
        for k in range(n_rep):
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
                "plant_height_cm": ht + (k - 4.5) * 1.1,
                "blade_length_mm": bl + (k - 4.5) * 1.6,
                "blade_width_mm": bw + (k - 4.5) * 0.8,
                "aspect_ratio": ar + (k - 4.5) * 0.05,
                "petiole_length_mm": pet + (k - 4.5) * 1.0,
                "petiole_to_blade_ratio": round((pet + k) / max(bl, 1.0), 2),
                "cauline_blade_length_mm": 110.0 if sp == "Packera millefolium" else bl * 0.6,
                "capitula_count": cap + (k % 5),
                "corymb_span_mm": 65.0 + k * 4.0,
                "involucre_height_mm": 3.4 if sp == "Packera aurea" else (inv + (k % 3) * 0.2),
                "doy": doy + k * 2,
                "is_active_anthesis": "1",
                "fine_soil_ph": ph + (k % 3) * 0.1,
                "nwpl_indicator_code": "FACU",
                "voucher_ploidy_level": "2x",
            })
    # Uncalibrated and Cauline_Only_Fallback sentinels that MUST be masked
    rows.append({**rows[0], "catalogNumber": "SYN_UNCAL", "is_calibrated_mm": "0", "blade_length_mm": 9999.0, "plant_height_cm": 999.0})
    rows.append({**rows[0], "catalogNumber": "SYN_CAULINE_ONLY", "is_calibrated_mm": "1", "morph_tier_source": "Cauline_Only_Fallback", "blade_length_mm": 8888.0})
    return rows


def _assert_tsv_graph_valid(tc: unittest.TestCase, tsv_path: Path) -> list[dict[str, str]]:
    with tsv_path.open("r", encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    tc.assertTrue(rows, f"Empty FloraManager TSV: {tsv_path}")
    by_scope: dict[tuple[str, str], list[dict[str, str]]] = {}
    for r in rows:
        tc.assertNotIn("***", r["lead_text"])
        tc.assertNotIn("***", r["target_taxon"])
        by_scope.setdefault((r["key_scope"], r["parent_species"]), []).append(r)
    for scope_key, srows in by_scope.items():
        cids = [int(r["couplet_id"]) for r in srows]
        cid_set = set(cids)
        for cid in cid_set:
            tc.assertEqual(cids.count(cid), 2, f"Couplet {cid} in {scope_key} must appear twice")
        for r in srows:
            nxt = r["next_couplet_id"].strip()
            tgt = r["target_taxon"].strip()
            tc.assertNotEqual(bool(nxt), bool(tgt), f"Lead must be either internal or terminal: {r}")
            if nxt:
                tc.assertIn(int(nxt), cid_set)
                tc.assertGreater(int(nxt), int(r["couplet_id"]))
    return rows


class TestFSUSDichotomousKeyEngine(unittest.TestCase):
    """Tests FSUS two-tier structure, multi-entry routing, Stage 6 translation, and 1-vs-N parity."""

    def test_icn_authorship_abbreviated_terminals_and_dubia_synonymy(self) -> None:
        reg = load_taxonomy_registries(PROJECT_ROOT)
        bmap = reg["backbone"]

        # Full account header keeps authors; key terminal uses author-free abbreviated genus
        t_sp, syn_sp = format_fsus_taxon_terminal("Packera obovata", backbone_map=bmap)
        self.assertEqual(t_sp, "***Packera obovata*** (Muhl. ex Willd.) W.A. Weber & Á. Löve")
        self.assertIn("*Senecio", syn_sp)
        self.assertEqual(format_fsus_abbreviated_key_terminal("Packera obovata"), "***P. obovata***")
        self.assertEqual(format_fsus_abbreviated_key_terminal("Packera memmingeri"), "***P.*** ×***memmingeri***")
        self.assertEqual(
            format_fsus_abbreviated_key_terminal("Packera paupercula var. appalachiana A.M.Mahoney"),
            "***P. paupercula*** var. ***appalachiana***",
        )
        self.assertEqual(
            format_fsus_abbreviated_key_terminal("Packera paupercula", in_part_note="in part, var. pseudotomentosa"),
            "***P. paupercula*** (in part, var. *pseudotomentosa*)",
        )

        # Packera dubia restores = Packera tomentosa first in end-synonymy
        t_dub, syn_dub = format_fsus_taxon_terminal(
            "Packera dubia",
            backbone_map=bmap,
            primary_synonyms=("Packera tomentosa (Michx.) C. Jeffrey", "Senecio tomentosus Michx."),
        )
        self.assertEqual(t_dub, "***Packera dubia*** (Spreng.) Trock & Mabb.")
        self.assertTrue(syn_dub.startswith("[= *Packera tomentosa* (Michx.) C. Jeffrey;"))

        # Autonym, uncombined variety, species resurrection, and province/state ordering
        t_aut, _ = format_fsus_taxon_terminal("Packera obovata var. obovata", backbone_map=bmap)
        self.assertEqual(t_aut, "***Packera obovata*** (Muhl. ex Willd.) W.A. Weber & Á. Löve var. ***obovata***")
        t_rot, syn_rot = format_fsus_taxon_terminal(
            "Packera obovata var. rotundata",
            backbone_map=bmap,
            concept_row={"basionym_name": "Senecio obovatus var. rotundus Britton", "nomenclatural_action_needed": "Requires_Packera_Comb_Nov", "taxonomic_verdict": "Recognize_Valid_Variety"},
        )
        self.assertEqual(t_rot, "***Packera obovata*** (Muhl. ex Willd.) W.A. Weber & Á. Löve var. ***rotundata*** (Britton) comb. nov. ined.")
        self.assertEqual(syn_rot, "[= *Senecio obovatus* var. *rotundus* Britton]")
        provs = map_ecoregions_to_fsus_provinces(["Blue_Ridge", "Piedmont", "Southeastern_Plains", "Ozark_Highlands", "Erie_Drift_Plain"])
        self.assertEqual(provs, ["Mt", "Pd", "Cp", "Oz", "Gl"])
        east, west = sort_subnations_floristically(["TX", "NC", "ME", "ON", "NM"], eastern_scope_only=True)
        self.assertEqual(east, ["ON", "ME", "NC", "TX"])
        self.assertEqual(west, ["NM"])

    def test_two_tier_multi_entry_noncollapsing_and_cv_guards(self) -> None:
        rows = _make_synthetic_cohort_rows()
        audit_rows = [
            {
                "parent_species": "Packera obovata",
                "concept_id": "packera_obovata__rotundata",
                "canonical_concept": "Packera obovata var. rotundata",
                "recommended_packera_var_name": "Packera obovata var. rotundata",
                "basionym_name": "Senecio obovatus var. rotundus Britton",
                "nomenclatural_action_needed": "Requires_Packera_Comb_Nov",
                "taxonomic_verdict": "Retain_Recognized_Variety_Pending_Evidence",
            },
            {
                "parent_species": "Packera obovata",
                "concept_id": "packera_obovata__elongata",
                "canonical_concept": "Packera obovata var. elongata",
                "recommended_packera_var_name": "Packera obovata var. elongata",
                "basionym_name": "Senecio elongatus Pursh",
                "nomenclatural_action_needed": "Requires_Packera_Comb_Nov",
                "taxonomic_verdict": "Retain_in_Synonymy",
            },
        ]
        reg = load_taxonomy_registries(PROJECT_ROOT)
        sp_grp, sp_met, var_grp_by_sp, var_met_by_sp = collect_two_tier_species_and_varieties(rows, audit_rows, [], reg)
        # Species stays intact at genus level while varieties nest under parent species!
        self.assertIn("Packera obovata", sp_grp)
        self.assertIn("Packera obovata", var_grp_by_sp)
        self.assertIn("Packera obovata var. obovata", var_grp_by_sp["Packera obovata"])
        self.assertIn("Packera obovata var. rotundata", var_grp_by_sp["Packera obovata"])

        sp_profs = build_taxon_field_profiles(sp_grp, sp_met, reg, threads=1)
        by_sp = {p.parent_species: p for p in sp_profs}
        # Dissected pinna-fragment inversion suppressed on P. millefolium; involucre under-read suppressed on P. aurea
        self.assertNotIn("blade_length_mm", by_sp["Packera millefolium"].quants)
        self.assertNotIn("involucre_height_mm", by_sp["Packera aurea"].quants)
        # Real sporophytic 2n counts (zero 2n = 2x!)
        self.assertIn("44", by_sp["Packera aurea"].cytotypes)
        self.assertEqual(by_sp["Packera dubia"].cytotypes, "46")
        self.assertFalse(by_sp["Packera cymbalaria"].is_in_fsus)
        self.assertTrue(by_sp["Packera glabella"].is_in_fsus)

        leads = build_fsus_key_graph(sp_profs, allow_multi_entry=True)
        key_lines = render_fsus_indented_key_lines(sp_profs, allow_multi_entry=True)
        acct_lines = render_fsus_taxon_accounts_lines(sp_profs)
        var_profs = build_taxon_field_profiles(var_grp_by_sp["Packera obovata"], var_met_by_sp["Packera obovata"], reg, threads=1)
        var_accts = "\n".join(render_fsus_taxon_accounts_lines(var_profs))
        full_md = "\n".join(key_lines + [""] + acct_lines + [var_accts])

        # Non-collapsing &emsp; indentation + matching unprimed integer periods (`1. `)
        nums = [int(m.group(1)) for ln in key_lines if (m := re.match(r"^(?:&emsp;)*(\d+)\. ", ln))]
        self.assertEqual(len(nums), len(key_lines))
        for k in set(nums):
            self.assertEqual(nums.count(k), 2)
        self.assertTrue(any(ln.startswith("&emsp;") for ln in key_lines))
        self.assertNotRegex(full_md, r"\b\d+'\.?")

        # P. millefolium and P. x memmingeri pair inside dissected clade (Couplets 2 and 3)
        c3_targets = {ld.target_taxon_key for ld in leads if ld.couplet_id == 3}
        self.assertEqual(c3_targets, {"Packera memmingeri", "Packera millefolium"})

        # Multi-entry (in part) exits present for polymorphic species (P. paupercula, P. obovata, P. pseudaurea, P. plattensis)
        self.assertTrue(any("var. *pseudotomentosa*" in ln for ln in key_lines))
        self.assertTrue(any("non-stoloniferous" in ln for ln in key_lines))
        self.assertTrue(any("P. pseudaurea" in ln and "in part" in ln for ln in key_lines))

        # Abbreviated-genus author-free terminals (zero author citations on key leads!)
        term_lines = [ln for ln in key_lines if " ... " in ln]
        for tln in term_lines:
            self.assertRegex(tln, r" \.\.\. \*\*\*P\.")
            self.assertNotIn("Weber", tln)
            self.assertNotIn("Jeffrey", tln)

        # Zero CV jargon, zero em/en dashes or double hyphens, zero 2n = 2x, zero sentinels
        for tok in BANNED_CV_KEY_TOKENS:
            self.assertNotIn(tok, full_md)
        for bad in ("\u2014", "\u2013", "--", "2n = 2x", "9999", "8888", "999 cm", "(n = "):
            self.assertNotIn(bad, full_md)
        self.assertIn("= *Packera tomentosa* (Michx.) C. Jeffrey", full_md)
        self.assertIn("> *Senecio elongatus* Pursh", full_md)
        self.assertIn("Retained at varietal rank pending targeted genomic and ecological verification.", var_accts)

    def test_stage6a_vestiture_translation_and_orbicular_novel_priors(self) -> None:
        # 1. NCU00470035 floodplain voucher MUST NEVER be assigned cedar glades/limestone outcrops from SGMC Carbonate_Calcareous!
        pri_fl = _novel_entity_habitat_and_foliar_priors(
            {"states_counties": "Florida: Gadsden", "substrate_contrast_note": "lith=Carbonate_Calcareous vs Siliciclastic_Consolidated; hab=NA vs Wetland_Seep"},
            [{
                "aspect_ratio": "1.05", "blade_length_mm": "70.4", "petiole_length_mm": "72.5", "basal_cordate_index": "0.08",
                "locality": "Growing in a flood plain just north of the Highbridge Rd. bridge that crosses the Little River ; In full canopy cover forming dense stoloniferous colonies with some stems even climbing vertically on tree trunks",
            }],
            "Packera aurea",
        )
        self.assertIn("broadly ovate to suborbicular", pri_fl["base_phrase"])
        self.assertNotIn("narrowly oblanceolate", pri_fl["base_phrase"])
        self.assertIn("floodplain", pri_fl["habitat_phrase"].lower())
        self.assertIn("stoloniferous", pri_fl["stolon_habit"].lower())
        for hallucinated in ("cedar glade", "limestone", "dolostone", "outcrop"):
            self.assertNotIn(hallucinated, pri_fl["habitat_phrase"].lower())
            self.assertNotIn(hallucinated, pri_fl["diagnostic_cue"].lower())

        # 2. Place-only voucher label (Joe Mountain) MUST NEVER invent exfoliating granitic outcrops from SGMC Felsic_Granitic_Gneiss!
        pri_jm = _novel_entity_habitat_and_foliar_priors(
            {"states_counties": "North Carolina: Alexander", "substrate_contrast_note": "lith=Felsic_Granitic_Gneiss vs Unconsolidated_Sedimentary"},
            [{"aspect_ratio": "3.6", "blade_length_mm": "66.2", "petiole_length_mm": "19.1", "basal_cordate_index": "-0.06", "locality": 'Joe Mountain ("Big Joe")'}],
            "Packera dubia",
        )
        self.assertIn("Joe Mountain", pri_jm["diagnostic_cue"])
        self.assertIn("habitat unrecorded on voucher label", pri_jm["habitat_phrase"])
        self.assertIn("much shorter than blades", pri_jm["base_phrase"])
        for hallucinated in ("exfoliating", "granitic", "gneiss", "outcrop"):
            self.assertNotIn(hallucinated, pri_jm["habitat_phrase"].lower())
            self.assertNotIn(hallucinated, pri_jm["diagnostic_cue"].lower())

        # Stage 6A Packera dubia wool density split translates dichotomous_key_character_table.csv cleanly
        with tempfile.TemporaryDirectory(prefix="fsus_s6a_vest_") as td:
            tmp = Path(td)
            tq = tmp / "triage_queue.csv"
            dg = tmp / "candidate_lineage_diagnosability.csv"
            kt = tmp / "dichotomous_key_character_table.csv"
            s6_rows = []
            for i in range(12):
                s6_rows.append({
                    "catalogNumber": f"E_{i}", "species_standardized": "Packera dubia",
                    "candidate_lineage": "Sensu_Stricto_Primary_Range_Core", "stateProvince": "NC",
                    "regional_group": "Middle_Atlantic_Coastal_Plain", "is_calibrated_mm": "1",
                    "blade_length_mm": 61.0 + i * 0.5, "petiole_length_mm": 38.0 + i * 0.4,
                    "vest_wool_whiteness_idx": 1.25 + i * 0.02, "vest_white_wool_frac": 0.36,
                    "abaxial_cie_l_sheet_delta": 1.05, "doy": 105, "is_active_anthesis": "1",
                })
                s6_rows.append({
                    "catalogNumber": f"W_{i}", "species_standardized": "Packera dubia",
                    "candidate_lineage": "Western_South_Central_Plains_Disjunct", "stateProvince": "TX",
                    "regional_group": "South_Central_Plains", "is_calibrated_mm": "1",
                    "blade_length_mm": 48.0 + i * 0.4, "petiole_length_mm": 30.0 + i * 0.3,
                    "vest_wool_whiteness_idx": 0.48 + i * 0.01, "vest_white_wool_frac": 0.04,
                    "abaxial_cie_l_sheet_delta": 0.28, "doy": 102, "is_active_anthesis": "1",
                })
            with tq.open("w", encoding="utf-8", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(s6_rows[0].keys())); w.writeheader(); w.writerows(s6_rows)
            with dg.open("w", encoding="utf-8", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=["candidate_lineage", "recommended_rank", "passes_conformal_diagnosability"])
                w.writeheader()
                w.writerow({"candidate_lineage": "Sensu_Stricto_Primary_Range_Core", "recommended_rank": "Sensu_Stricto_Typical_Lineage", "passes_conformal_diagnosability": "TRUE"})
                w.writerow({"candidate_lineage": "Western_South_Central_Plains_Disjunct", "recommended_rank": "Formal_Subspecies_or_Variety", "passes_conformal_diagnosability": "TRUE"})
            with kt.open("w", encoding="utf-8", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=["trait_name", "eta_sq", "kw_q_value"])
                w.writeheader()
                w.writerow({"trait_name": "vest_wool_whiteness_idx", "eta_sq": "0.1939", "kw_q_value": "2e-23"})
                w.writerow({"trait_name": "blade_length_mm", "eta_sq": "0.0863", "kw_q_value": "3e-10"})

            md = build_stage6_infraspecific_fsus_key_md(tq, None, None, dg, "Packera dubia", key_table_csv=kt, threads=1)
            self.assertIn("densely and persistently white-lanate", md)
            self.assertIn("sparsely cobwebby-floccose to tardily glabrescent", md)
            self.assertIn("***P. dubia*** var. ***dubia***", md)
            self.assertIn("***P. dubia*** var. 1", md)
            self.assertNotIn("Western_South_Central_Plains_Disjunct", md)
            self.assertNotIn("Untypified_Lineage", md)
            self.assertNotIn("granitic flatrock margins", md)

    def test_dual_scope_bundles_graph_isomorphism_and_1_vs_4_parity(self) -> None:
        rows = _make_synthetic_cohort_rows()
        with tempfile.TemporaryDirectory(prefix="fsus_bundle_") as td:
            tmp = Path(td)
            tq_csv = tmp / "triage_queue.csv"
            with tq_csv.open("w", encoding="utf-8", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)

            # Bit-exact 1-vs-4 worker parity
            md_1 = build_step07_run_fsus_key_section(tq_csv, threads=1)
            md_4 = build_step07_run_fsus_key_section(tq_csv, threads=4)
            self.assertTrue(md_1)
            self.assertEqual(md_1, md_4)

            # Monograph dual-scope export: FSUS_Southeastern excludes P. cymbalaria; Eastern_NA includes it
            mono_root = tmp / "eastern_na_test"
            g2_tables = mono_root / "00_genus_wide" / "02_purified_genus" / "data" / "tables"
            g2_tables.mkdir(parents=True, exist_ok=True)
            (g2_tables / "triage_queue.csv").write_text(tq_csv.read_text(encoding="utf-8"), encoding="utf-8")
            audit_ob = [{
                "parent_species": "Packera obovata", "concept_id": "packera_obovata__rotundata",
                "canonical_concept": "Packera obovata var. rotundata", "recommended_packera_var_name": "Packera obovata var. rotundata",
                "basionym_name": "Senecio obovatus var. rotundus Britton",
                "nomenclatural_action_needed": "Requires_Packera_Comb_Nov", "taxonomic_verdict": "Retain_Recognized_Variety",
            }]
            ena_md = build_monograph_genus_fsus_key_section(mono_root, [], audit_ob, threads=2)
            self.assertTrue(ena_md)
            for stem in ("FSUS_Southeastern_Packera_Key", "Eastern_NA_Packera_FSUS_Key"):
                for ext in (".md", ".txt", ".tsv"):
                    self.assertTrue((mono_root / f"{stem}{ext}").is_file())
                txt_body = (mono_root / f"{stem}.txt").read_text(encoding="utf-8")
                self.assertNotIn("***", txt_body)
                self.assertNotIn("&emsp;", txt_body)
                self.assertIn("\t2. ", txt_body)
                _assert_tsv_graph_valid(self, mono_root / f"{stem}.tsv")

            fsus_md = (mono_root / "FSUS_Southeastern_Packera_Key.md").read_text(encoding="utf-8")
            self.assertNotIn("cymbalaria", fsus_md)
            self.assertIn("cymbalaria", ena_md)
            self.assertIn("**Key to the varieties of *Packera obovata***", fsus_md)
            self.assertIn("***P. obovata*** var. ***rotundata***", fsus_md)

            # Novel CLI mode writes isolated provisional key + .txt + .tsv using clean P. <sp> var. 1 syntax
            cons_csv, vouch_csv, out_nov = tmp / "cons.csv", tmp / "vouch.csv", tmp / "Novel_Taxa_FSUS_Key.md"
            cons_rows = [
                {
                    "novel_entity_id": "PA_SAND_1", "n_vouchers": "1", "catalog_numbers": "NCU_PA1",
                    "states_counties": "Pennsylvania: Fayette", "target_parent_or_sister": "Packera anonyma",
                    "morph_nearest_taxon": "Packera anonyma", "stream_morphology": "NESTED", "stream_ecology": "DIVERGENT",
                    "recommended_rank": "Recommended_Infraspecific_Variety",
                    "substrate_contrast_note": "lith=Siliciclastic_Consolidated vs Carbonate_Calcareous",
                    "sympatric_congeners": "Packera obovata",
                },
                {
                    "novel_entity_id": "FRAG_NO_MORPH", "n_vouchers": "1", "catalog_numbers": "NCU_F1",
                    "states_counties": "North Carolina: Alexander", "target_parent_or_sister": "Packera dubia",
                    "morph_nearest_taxon": "", "stream_morphology": "MISSING", "stream_ecology": "PARTIAL",
                    "recommended_rank": "Provisional_Single_Stream_Pending_Evidence",
                    "substrate_contrast_note": "", "sympatric_congeners": "Packera anonyma",
                },
            ]
            with cons_csv.open("w", encoding="utf-8", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(cons_rows[0].keys())); w.writeheader(); w.writerows(cons_rows)
            v_row = {**rows[5], "novel_entity_id": "PA_SAND_1", "catalogNumber": "NCU_PA1", "stateProvince": "PA", "regional_group": "Central_Appalachians", "capitula_count": "0"}
            with vouch_csv.open("w", encoding="utf-8", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(v_row.keys())); w.writeheader(); w.writerow(v_row)

            self.assertEqual(fsus_cli_main(["--mode", "novel", "--input-csv", str(tq_csv), "--consensus-csv", str(cons_csv), "--voucher-csv", str(vouch_csv), "--out-md", str(out_nov), "-j", "2"]), 0)
            nov_txt = out_nov.read_text(encoding="utf-8")
            self.assertIn("***P. anonyma*** var. 1", nov_txt)
            self.assertNotIn("Putative_Novel", nov_txt)
            self.assertIn("FRAG_NO_MORPH", nov_txt)
            _assert_tsv_graph_valid(self, out_nov.with_suffix(".tsv"))

    @unittest.skipIf(SKIP_R_COND, "Skipping warm-R FSUS bridge check under fast audit or missing Rscript.")
    def test_warm_r_fsus_key_bridge(self) -> None:
        r_code = r"""
args <- commandArgs(trailingOnly = TRUE)
out_json <- args[1L]
if (!exists("build_validated_varietal_dichotomous_key_md_fsus", mode = "function")) source("plantmatics/synthesis/discovery/step07_fsus_key_bridge.R")
if (!exists("parse_herbarium_habitat_text", mode = "function")) source("plantmatics/ecology/edaphic/step05_habitat_text_utils.R")
hab_chk <- parse_herbarium_habitat_text(data.frame(
  locality = c("Growing in a flood plain just north of Highbridge Rd.", "Growing in the cracks of large snadstone boulders and cliffs", 'Joe Mountain ("Big Joe")'),
  stringsAsFactors = FALSE
))
stopifnot(identical(as.character(hab_chk), c("Wetland_Seep", "Shale_Siliceous_Barren", "Unclassified")))
df <- data.frame(
  catalogNumber = sprintf("C%02d", 1:24), plant_individual_id = 0L, species_standardized = "Packera obovata",
  stateProvince = c(rep("NC", 12L), rep("MO", 12L)), regional_group = c(rep("Blue_Ridge", 12L), rep("Ozark_Highlands", 12L)),
  is_calibrated_mm = TRUE, is_active_anthesis = TRUE, doy = c(rep(112, 12L), rep(105, 12L)),
  blade_length_mm = c(seq(30, 52, length.out = 12L), seq(18, 29, length.out = 12L)),
  blade_width_mm = c(seq(14, 24, length.out = 12L), seq(16, 26, length.out = 12L)),
  aspect_ratio = c(rep(2.1, 12L), rep(1.2, 12L)), plant_height_cm = c(rep(34, 12L), rep(24, 12L)),
  fine_soil_ph = c(rep(5.8, 12L), rep(6.9, 12L)), stringsAsFactors = FALSE
)
aud <- data.frame(
  parent_species = "Packera obovata", concept_id = "packera_obovata__rotundata",
  canonical_concept = "Packera obovata var. rotundata", recommended_packera_var_name = "Packera obovata var. rotundata",
  nomenclatural_action_needed = "Requires_Packera_Comb_Nov", taxonomic_verdict = "Recognize_Valid_Variety",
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
                self.assertIn("1. ", txt)
                self.assertNotIn("1'.", txt)
                self.assertIn("***P. obovata*** var. ***obovata***", txt)
                self.assertIn("***P. obovata*** var. ***rotundata***", txt)
                self.assertNotIn("Plants with contrasting combination", txt)


if __name__ == "__main__":
    unittest.main()
