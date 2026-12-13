#!/usr/bin/env python3
"""Hermetic Warm-R & SQLite suite for conservative Phase C3 voucher recruitment, wrapped ICN slips, and 300-DPI range maps."""

from __future__ import annotations

import json
from pathlib import Path
import sqlite3
import sys
import tempfile
import unittest
from typing import Any, Dict, List, Sequence

import numpy as np
import pandas as pd
from PIL import Image

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from scripts.core.db import get_db_connection, upsert_vouchers_records
from scripts.figures.regenerate_run_figures import discover_regeneration_targets
from scripts.pipeline.recruit_and_map_delimited_taxa import (
    collect_delimited_taxa_concepts,
    run_followup_recruitment_and_mapping,
)
from scripts.pipeline.step07_followup_corpus_utils import fetch_vhc_maps_and_rivals, hydrate_master_from_sqlite
from scripts.pipeline.step07_followup_gis_and_export import format_icn_slip_determination_label
from scripts.pipeline.step07_followup_slip_renderer import render_archival_annotation_slips_png
from scripts.pipeline.step07_phase_c_orchestrator import collect_stage6b_varieties_and_complexes
from scripts.tests._r_session import figures_enabled, rscript_available, run_warm_r_cmd
from scripts.tests._sqlite_test_fixtures import open_cloned_test_db


def _build_synthetic_recruitment_fixture() -> Dict[str, Any]:
    """Create a deterministic multi-taxon cohort testing all conservative recruitment invariants."""
    rng = np.random.default_rng(2026)
    rows: List[Dict[str, Any]] = []

    def _mk(
        cat: str, sp: str, pc1: float, pc2: float, ar: float, lat: Any, lon: Any,
        tier: str = "Tier_2_Silver", inst: str = "NCU", pid: int = 0, is_type: bool = False,
        l4: str = "45c", lith: str = "Granitic_Felsic", azonal: bool = True, ph: float = 5.0,
        bio1: float = 12.2, elev: float = 480.0, st: str = "North Carolina", cty: str = "Rowan",
        exs: str = "", sens: bool = False, sub: str = "Confirmed_Conspecific",
        g_tier: str = "", g_pred: str = "", g_prob: Any = np.nan,
    ) -> Dict[str, Any]:
        return {
            "catalogNumber": cat, "plant_individual_id": pid, "institutionCode": inst,
            "species_standardized": sp, "determiner_tier": tier, "is_type_specimen": is_type,
            "type_status": "Holotype" if is_type else "", "concept_synonymy_status": "Accepted",
            "PC1": round(pc1, 4), "PC2": round(pc2, 4), "aspect_ratio": round(ar, 4),
            "solidity": round(0.85 if pc1 < 2.0 else 0.52, 4), "is_calibrated_mm": True,
            "decimalLatitude": lat, "decimalLongitude": lon, "is_centroid_or_inst_coord": False,
            "is_sensitive_locality": sens, "epa_l4_code": l4, "epa_l4_name": l4,
            "sgmc_lithology_class": lith, "is_azonal_lithology": azonal,
            "fine_soil_ph": ph, "elevation_m": elev, "bio1_temp_mean": bio1,
            "stateProvince": st, "county": cty,
            "exsiccatae_key": exs or f"EXS_{cat}", "recordedBy": f"Coll_{cat}", "recordNumber": cat,
            "taxonomic_treatment_subtype": sub,
            "geno_linkage_tier": g_tier, "geno_predicted_taxon": g_pred, "geno_posterior_prob": g_prob,
        }

    for i in range(26):
        rows.append(_mk(
            f"PAR_SS_{i:02d}", "Packera aurea",
            float(rng.normal(0.0, 0.35)), float(rng.normal(0.0, 0.35)), float(rng.normal(1.2, 0.12)),
            35.2 + 0.08 * (i % 5), -80.4 - 0.08 * (i // 5),
            l4="45a", lith="Alluvial_Matrix", azonal=False, ph=6.5, bio1=15.0 + float(rng.normal(0, 0.6)),
            elev=210.0 + float(rng.normal(0, 25.0)), cty="Mecklenburg",
        ))
    for i in range(8):
        rows.append(_mk(
            f"PEER_SS_{i:02d}", "Packera obovata",
            float(rng.normal(-1.8, 0.35)), float(rng.normal(-1.2, 0.35)), float(rng.normal(1.0, 0.12)),
            35.5 + 0.06 * i, -80.8 - 0.05 * i,
            l4="45b", lith="Carbonate_Calcareous", azonal=False, ph=7.1, bio1=14.4, elev=260.0, cty="Iredell",
        ))
    # Recognized rival variety in Ashe Co. NC to test sympatric county lock & specialist protection
    rival_rows: List[Dict[str, Any]] = []
    for i in range(4):
        rc = f"RIV_VAR_{i:02d}"
        rows.append(_mk(
            rc, "Packera aurea", -2.5 + 0.1 * i, 1.5 - 0.1 * i, 1.65 + 0.02 * i,
            36.40 + 0.02 * i, -81.45 - 0.02 * i, tier="Tier_1_Gold", l4="66g", lith="Mafic_Amphibolite",
            ph=6.2, bio1=11.0, elev=920.0, st="North Carolina", cty="Ashe",
        ))
        rival_rows.append({
            "catalogNumber": rc, "concept_id": "packera_aurea__rival", "parent_species": "Packera aurea",
            "assignment_role": "Candidate_Concept", "authority_tier": "Tier_1_Gold", "is_recognized_rival": True,
        })

    # 1. Species-rank Phase C2 novelty (N = 6 anchors in Rowan Co. NC, 45c Granitic_Felsic)
    nov_coords = [(35.00, -81.00), (35.04, -81.03), (35.08, -81.01), (35.02, -80.96), (35.06, -80.98), (35.05, -81.05)]
    nov_anc_cats: List[str] = []
    for i, (la, lo) in enumerate(nov_coords):
        cn = f"NOV_ANC_{i:02d}"
        nov_anc_cats.append(cn)
        rows.append(_mk(
            cn, "Packera sp. nov.", 6.0 + float(rng.normal(0, 0.20)), 5.0 + float(rng.normal(0, 0.20)),
            2.9 + float(rng.normal(0, 0.07)), la, lo, l4="45c", lith="Granitic_Felsic",
            ph=4.8 + 0.05 * i, bio1=12.2 + 0.1 * i, elev=475.0 + 5.0 * i, st="North Carolina", cty="Rowan",
        ))

    rows.append(_mk("HID_GOLD_PARENT", "Packera aurea", 6.1, 5.1, 2.95, 35.03, -81.02, tier="Tier_1_Gold", inst="NCU"))
    rows.append(_mk("HID_AUTONYM_GOLD", "Packera aurea", 6.05, 5.05, 2.92, 35.04, -81.01, tier="Tier_1_Gold", inst="GH"))
    rows.append(_mk("HID_PEER_GOLD", "Packera obovata", 6.02, 4.98, 2.88, 35.05, -81.00, tier="Tier_1_Gold", inst="NY"))
    rows.append(_mk("HID_PEER_SILVER", "Packera obovata", 6.04, 5.01, 2.91, 35.03, -81.00, tier="Tier_2_Silver", inst="MO"))
    rows.append(_mk("HID_RIVAL_VAR_GOLD", "Packera aurea", 6.05, 5.03, 2.92, 35.03, -81.01, tier="Tier_1_Gold", inst="GH", cty="Iredell"))
    rival_rows.append({
        "catalogNumber": "HID_RIVAL_VAR_GOLD", "concept_id": "packera_aurea__rival", "parent_species": "Packera aurea",
        "assignment_role": "Candidate_Concept", "authority_tier": "Tier_1_Gold", "is_recognized_rival": True,
    })
    rows.append(_mk("HID_ECO_DISCORD_IN_HULL", "Packera aurea", 6.08, 5.02, 2.94, 35.03, -81.01, inst="NCU", lith="Carbonate_Calcareous", ph=8.1, bio1=24.0, elev=40.0))
    rows.append(_mk("HID_COUNTY_OUTSIDE", "Packera aurea", 6.08, 4.95, 2.91, np.nan, np.nan, tier="Tier_3_Bronze", inst="UNC", l4="", lith="", ph=np.nan, bio1=np.nan, elev=np.nan, st="North Carolina", cty="Wake"))
    rows.append(_mk("HID_COUNTY_ANCHOR_OK", "Packera aurea", 6.06, 5.02, 2.93, np.nan, np.nan, tier="Tier_3_Bronze", inst="UNC", l4="", lith="", ph=np.nan, bio1=np.nan, elev=np.nan, st="North Carolina", cty="Rowan"))
    rows.append(_mk("PARENT_HOLO_TYPE", "Packera aurea", 6.04, 5.02, 2.90, 35.03, -81.01, tier="Tier_0_Type", is_type=True))
    rows.append(_mk("HID_MIXED_SHEET", "Packera aurea", 6.06, 5.04, 2.93, 35.02, -81.00, pid=1, inst="DUKE"))
    rows.append(_mk("HID_MIXED_SHEET", "Packera aurea", 0.05, -0.05, 1.18, 35.02, -81.00, pid=2, inst="DUKE"))
    rows.append(_mk("HID_DISJ_SINGLE", "Packera aurea", 6.03, 4.99, 2.90, 31.20, -84.20, inst="GA", l4="65g", lith="Sand_Matrix", ph=5.0, bio1=19.5, elev=60.0, st="Georgia", cty="Baker"))
    for j, (la_d, lo_d) in enumerate([(38.40, -78.80), (38.42, -78.82), (38.39, -78.79)]):
        rows.append(_mk(
            f"HID_DISJ_DEME_{j}", "Packera aurea", 6.05 + 0.02 * j, 5.01 - 0.02 * j, 2.91,
            la_d, lo_d, inst="VPI", l4="66a", lith="Granitic_Felsic", ph=4.9, bio1=12.3, elev=485.0,
            st="Virginia", cty="Rockingham", exs=f"VA_GATH_{j}",
        ))
    for j, (la_d, lo_d) in enumerate([(29.40, -82.30), (29.41, -82.31), (29.39, -82.29)]):
        rows.append(_mk(
            f"HID_DISJ_CLIM_BAD_{j}", "Packera aurea", 6.06, 5.02, 2.92,
            la_d, lo_d, inst="FLAS", l4="75a", lith="Granitic_Felsic", ph=4.9, bio1=24.5, elev=25.0,
            st="Florida", cty="Alachua", exs=f"FL_BAD_{j}",
        ))
    rows.append(_mk(
        "HID_DISJ_DNA", "Packera aurea", 6.04, 5.00, 2.91, 37.50, -79.50, inst="VPI", l4="66a",
        lith="Granitic_Felsic", ph=4.9, bio1=12.3, elev=480.0, st="Virginia", cty="Bedford",
        g_tier="G1_Direct_Voucher", g_pred="nov_flatrock_01", g_prob=0.99,
    ))

    # 2. Infraspecific Stage 6B variety (N = 3 anchors in Ashe Co. NC -> sympatric with rival variety!)
    var_anc_cats = ["VAR_TYPE_01", "VAR_ANC_02", "VAR_ANC_03"]
    for i, cn in enumerate(var_anc_cats):
        rows.append(_mk(
            cn, "Packera aurea", -5.5 + 0.15 * i, 5.5 - 0.12 * i, 0.55 + 0.02 * i,
            36.10 + 0.04 * i, -82.10 - 0.04 * i, tier="Tier_0_Type" if i == 0 else "Tier_1_Gold",
            is_type=(i == 0), l4="66e", lith="Mafic_Fen", ph=6.8, bio1=10.5, elev=980.0,
            st="North Carolina", cty="Ashe", sens=True,
        ))
    rows.append(_mk("HID_VAR_MATCH", "Packera aurea", -5.45, 5.48, 0.56, 36.12, -82.12, inst="NCU", l4="66e", lith="Mafic_Fen", ph=6.8, bio1=10.5, elev=980.0, st="North Carolina", cty="Ashe"))
    rows.append(_mk("HID_VAR_AUTONYM_GOLD", "Packera aurea", -5.43, 5.46, 0.56, 36.13, -82.13, tier="Tier_1_Gold", inst="GH", l4="66e", lith="Mafic_Fen", ph=6.8, bio1=10.5, elev=980.0, st="North Carolina", cty="Ashe"))
    rows.append(_mk("HID_PEER_VAR_BLOCK", "Packera obovata", -5.44, 5.49, 0.56, 36.11, -82.11, inst="NY", l4="66e", lith="Mafic_Fen", ph=6.8, bio1=10.5, elev=980.0, st="North Carolina", cty="Ashe"))
    rows.append(_mk("HID_COUNTY_RIVAL_BLOCK", "Packera aurea", -5.46, 5.47, 0.55, np.nan, np.nan, inst="NCU", l4="", lith="", ph=np.nan, bio1=np.nan, elev=np.nan, st="North Carolina", cty="Ashe"))

    # 3. Low-N (n = 2) narrow carbonate endemic in 67f Wythe Co. VA
    lown_cats = ["LOWN_ANC_01", "LOWN_ANC_02"]
    for i, cn in enumerate(lown_cats):
        rows.append(_mk(
            cn, "Packera aurea", -6.2 + 0.08 * i, -5.8 + 0.06 * i, 3.6 + 0.03 * i,
            36.94 + 0.01 * i, -81.08 - 0.01 * i, l4="67f", lith="Carbonate_Calcareous",
            ph=7.4, bio1=11.4, elev=680.0, st="Virginia", cty="Wythe",
        ))
    rows.append(_mk("HID_LOWN_EXACT", "Packera aurea", -6.16, -5.77, 3.62, 36.95, -81.09, inst="VPI", l4="67f", lith="Carbonate_Calcareous", ph=7.4, bio1=11.4, elev=680.0, st="Virginia", cty="Wythe"))
    rows.append(_mk("HID_LOWN_DIFF_L4", "Packera aurea", -6.16, -5.77, 3.62, 36.98, -81.15, inst="VPI", l4="67g", lith="Siliciclastic_Shale", ph=5.1, bio1=11.4, elev=680.0, st="Virginia", cty="Smyth"))

    # 4. Stage 6A untypified segregate
    s6a_anc_cats = [f"S6A_ANC_{i}" for i in range(4)]
    for i, cn in enumerate(s6a_anc_cats):
        rows.append(_mk(
            cn, "Packera aurea", 0.1 + 0.1 * i, -6.0 + 0.1 * i, 2.1 + 0.05 * i,
            34.4 + 0.05 * i, -79.5 - 0.05 * i, l4="65c", lith="Acid_Seep", ph=4.4, bio1=16.2, elev=110.0,
            st="North Carolina", cty="Moore",
        ))
    rows.append(_mk("HID_S6A_MATCH", "Packera aurea", 0.15, -5.95, 2.12, 34.43, -79.52, inst="USCH", l4="65c", lith="Acid_Seep", ph=4.4, bio1=16.2, elev=110.0, st="North Carolina", cty="Moore"))

    # 5. Single-anchor (n = 1) promoted Phase C2 variety with missing morphology + exact exsiccatae duplicate
    rows.append(_mk("NOMORPH_ANC_01", "Packera sp. nov.", np.nan, np.nan, np.nan, 36.66, -83.19, l4="67f", lith="Carbonate_Calcareous", ph=5.8, bio1=13.3, elev=420.0, st="Virginia", cty="Lee", exs="EXS_NOMORPH_01"))
    rows[-1]["solidity"] = np.nan
    rows.append(_mk("HID_NOMORPH_DUP", "Packera aurea", np.nan, np.nan, np.nan, 36.66, -83.19, inst="NCU", l4="67f", lith="Carbonate_Calcareous", ph=5.8, bio1=13.3, elev=420.0, st="Virginia", cty="Lee", exs="EXS_NOMORPH_01"))
    rows[-1]["solidity"] = np.nan

    quar_df = pd.DataFrame([
        _mk("QUAR_RECOVER", "Packera aurea", 6.07, 5.01, 2.94, 35.03, -81.04, inst="NCU", sub="Misidentification_Exclude_Ambiguous"),
        _mk("QUAR_TAPH_BLOCK", "Packera aurea", 6.09, 5.03, 2.95, 35.03, -81.03, inst="NCU", sub="Taphonomic_Artifact"),
    ])
    concepts = [
        {"concept_id": "nov_flatrock_01", "source_stage": "Phase_C2_Novel", "target_taxon_label": "nov_flatrock_01", "formal_or_provisional_name": "Packera sp. nov. [ined.: nov_flatrock_01]", "parent_species": "Packera aurea", "taxonomic_verdict": "Recommended_New_Species", "is_published_name": False, "nomenclatural_action_needed": "New_Taxon_Description_Required", "anchor_catalog_numbers": ";".join(nov_anc_cats), "type_catalog_numbers": "", "post_pub_autonym_catalog_numbers": "HID_AUTONYM_GOLD", "entity_cytotype": "", "protologue_ecoregions": "45c", "complex_peer_species": "Packera obovata"},
        {"concept_id": "packera_aurea__fenicola", "source_stage": "Stage_6B_Historical", "target_taxon_label": "Packera aurea var. fenicola", "formal_or_provisional_name": "Packera aurea var. fenicola", "parent_species": "Packera aurea", "taxonomic_verdict": "Resurrect_as_Valid_Variety", "is_published_name": True, "nomenclatural_action_needed": "None", "anchor_catalog_numbers": ";".join(var_anc_cats), "type_catalog_numbers": "VAR_TYPE_01", "post_pub_autonym_catalog_numbers": "HID_VAR_AUTONYM_GOLD", "entity_cytotype": "", "protologue_ecoregions": "66e", "complex_peer_species": ""},
        {"concept_id": "nov_low_n_01", "source_stage": "Phase_C2_Novel", "target_taxon_label": "nov_low_n_01", "formal_or_provisional_name": "Packera sp. nov. [ined.: nov_low_n_01]", "parent_species": "Packera aurea", "taxonomic_verdict": "Candidate_New_Variety_Pending_DNA", "is_published_name": False, "nomenclatural_action_needed": "New_Taxon_Description_Required", "anchor_catalog_numbers": ";".join(lown_cats), "type_catalog_numbers": "", "post_pub_autonym_catalog_numbers": "", "entity_cytotype": "", "protologue_ecoregions": "67f", "complex_peer_species": ""},
        {"concept_id": "stage6a__packera_aurea__sandhills_seep", "source_stage": "Stage_6A_Untypified", "target_taxon_label": "Sandhills_Seep_Lineage", "formal_or_provisional_name": "Packera aurea [untypified segregate: Sandhills_Seep_Lineage, ined.]", "parent_species": "Packera aurea", "taxonomic_verdict": "Formal_Subspecies_or_Variety", "is_published_name": False, "nomenclatural_action_needed": "Untypified_Lineage_Needs_Description", "anchor_catalog_numbers": ";".join(s6a_anc_cats), "type_catalog_numbers": "", "post_pub_autonym_catalog_numbers": "", "entity_cytotype": "", "protologue_ecoregions": "65c", "complex_peer_species": ""},
        {"concept_id": "nov_nomorph_1", "source_stage": "Phase_C2_Novel", "target_taxon_label": "nov_nomorph_1", "formal_or_provisional_name": "Packera aurea var. nov. [ined.: nov_nomorph_1]", "parent_species": "Packera aurea", "taxonomic_verdict": "Recommended_Infraspecific_Variety", "is_published_name": False, "nomenclatural_action_needed": "New_Taxon_Description_Required", "anchor_catalog_numbers": "NOMORPH_ANC_01", "type_catalog_numbers": "", "post_pub_autonym_catalog_numbers": "", "entity_cytotype": "", "protologue_ecoregions": "67f", "complex_peer_species": ""},
    ]
    comp_df = pd.DataFrame([{"species_standardized": "Packera aurea", "consensus_complex_id": 1}, {"species_standardized": "Packera obovata", "consensus_complex_id": 1}])
    return {"master_df": pd.DataFrame(rows), "quar_df": quar_df, "concepts": concepts, "comp_df": comp_df, "rival_vhc_df": pd.DataFrame(rival_rows)}


class TestFollowupRecruitmentAndRanges(unittest.TestCase):
    """Verify conservative recruitment, spatial/ecological AND gate, SQLite hydration, wrapped slips, and 300-DPI maps."""

    def test_icn_labels_stage6a_gate_sqlite_hydration_and_rivals(self) -> None:
        self.assertEqual(
            format_icn_slip_determination_label({
                "source_stage": "Stage_6B_Historical", "is_published_name": True,
                "formal_or_provisional_name": "Packera paupercula var. savannarum R.R.Kowal",
                "nomenclatural_action_needed": "Existing_Packera_Comb_Available",
            }),
            "Packera paupercula var. savannarum R.R.Kowal",
        )
        self.assertIn("[comb. nov. ined.]", format_icn_slip_determination_label({
            "source_stage": "Stage_6B_Historical", "is_published_name": True,
            "formal_or_provisional_name": "Packera aurea var. minor",
            "nomenclatural_action_needed": "Requires_Packera_Comb_Nov",
        }))
        self.assertIn("sp. nov. [ined.:", format_icn_slip_determination_label({
            "source_stage": "Phase_C2_Novel", "is_published_name": False,
            "concept_id": "nov_01", "parent_species": "Packera dubia", "taxonomic_verdict": "Candidate_New_Species_Pending_DNA",
        }))

        with tempfile.TemporaryDirectory(prefix="fup_collect_") as td:
            root = Path(td)
            for sp_dir, rk_s6a, c_lbl in [
                ("Packera_aurea", "Formal_Subspecies_or_Variety", "Untyp_Lin_Valid"),
                ("Packera_dubia", "Formal_Subspecies_or_Variety", "Western_Plains_Genomic"),
                ("Packera_schweinitziana", "Allopatric_Disjunct_Lineage (Morphologically_Overlapping)", "Unpromoted_Overlap_Skip"),
            ]:
                s6_rep = root / sp_dir / "06_lineage_diagnosability" / "outputs" / "reports"
                s6_tbl = root / sp_dir / "06_lineage_diagnosability" / "data" / "tables"
                for d in (s6_rep, s6_tbl):
                    d.mkdir(parents=True, exist_ok=True)
                pd.DataFrame([{"candidate_lineage": c_lbl, "recommended_rank": rk_s6a, "available_basionym": "None_Matched (Untypified_Lineage)"}]).to_csv(
                    s6_rep / "candidate_lineage_diagnosability.csv", index=False
                )
                pd.DataFrame([{"catalogNumber": f"{c_lbl}_1", "candidate_lineage": c_lbl}]).to_csv(s6_tbl / "triage_queue.csv", index=False)

            s6_rep_a = root / "Packera_aurea" / "06_lineage_diagnosability" / "outputs" / "reports"
            nov_d = root / "08_novel_taxa_evaluation"
            nov_d.mkdir(parents=True, exist_ok=True)
            pd.DataFrame([
                {"concept_id": "packera_aurea__var_a", "parent_species": "Packera aurea", "canonical_concept": "Senecio aureus var. a", "recommended_packera_var_name": "Packera aurea var. a", "taxonomic_verdict": "Resurrect_as_Valid_Variety", "merged_into_priority_concept": "", "nomenclatural_action_needed": "None"},
                {"concept_id": "packera_aurea__var_pend", "parent_species": "Packera aurea", "canonical_concept": "Packera aurea var. pend", "recommended_packera_var_name": "Packera aurea var. pend", "taxonomic_verdict": "Retain_Recognized_Variety_Pending_Evidence", "merged_into_priority_concept": "", "nomenclatural_action_needed": "Existing_Packera_Comb_Available"},
                {"concept_id": "packera_aurea__syn_b", "parent_species": "Packera aurea", "canonical_concept": "Senecio aureus var. b", "recommended_packera_var_name": "Packera aurea var. b", "taxonomic_verdict": "Retain_in_Synonymy", "merged_into_priority_concept": "", "nomenclatural_action_needed": "None"},
            ]).to_csv(s6_rep_a / "historical_infraspecific_audit.csv", index=False)
            pd.DataFrame([
                {"catalogNumber": "VAR_A_1", "recommended_infraspecific_taxon": "Packera aurea var. a"},
                {"catalogNumber": "VAR_A_2", "recommended_infraspecific_taxon": "Packera aurea var. a"},
                {"catalogNumber": "VAR_P_1", "recommended_infraspecific_taxon": "Packera aurea var. pend"},
            ]).to_csv(s6_rep_a / "curatorial_infraspecific_determinations.csv", index=False)
            pd.DataFrame([
                {"novel_entity_id": "nov_pend_1", "recommended_rank": "Candidate_New_Species_Pending_DNA", "target_parent_or_sister": "Packera aurea", "matched_confirmed_variety": "", "catalog_numbers": "NP1;NP2"},
                {"novel_entity_id": "nov_single_1", "recommended_rank": "Recommended_Infraspecific_Variety", "target_parent_or_sister": "Packera aurea", "matched_confirmed_variety": "", "catalog_numbers": "NS1"},
                {"novel_entity_id": "nov_match_var", "recommended_rank": "Matches_Confirmed_Variety", "target_parent_or_sister": "Packera aurea", "matched_confirmed_variety": "Packera aurea var. a", "catalog_numbers": "VAR_A_3"},
            ]).to_csv(nov_d / "Novel_Taxa_Consensus_Summary.csv", index=False)
            pd.DataFrame([
                {"novel_entity_id": "nov_pend_1", "catalogNumber": "NP1"}, {"novel_entity_id": "nov_pend_1", "catalogNumber": "NP2"},
                {"novel_entity_id": "nov_single_1", "catalogNumber": "NS1"}, {"novel_entity_id": "nov_match_var", "catalogNumber": "VAR_A_3"},
            ]).to_csv(nov_d / "Novel_Taxa_Voucher_Details.csv", index=False)

            s6b_df, _ = collect_stage6b_varieties_and_complexes(root, root)
            self.assertEqual(sorted(s6b_df["catalogNumber"].tolist()), ["VAR_A_1", "VAR_A_2", "VAR_P_1"])
            concepts = collect_delimited_taxa_concepts(parent_dir=root)
            by_id = {c["concept_id"]: c for c in concepts}
            self.assertEqual(
                set(by_id.keys()),
                {"packera_aurea__var_a", "packera_aurea__var_pend", "stage6a__packera_aurea__untyp_lin_valid", "stage6a__packera_dubia__western_plains_genomic", "nov_pend_1", "nov_single_1"},
            )
            self.assertNotIn("stage6a__packera_schweinitziana__unpromoted_overlap_skip", by_id)

            fup_d = root / "09_followup_annotation_and_ranges"
            fup_d.mkdir()
            (fup_d / "followup_recruitment_manifest.json").write_text("{}", encoding="utf-8")
            self.assertIn(fup_d.resolve(), discover_regeneration_targets(parent_dir=root)["followup_ranges"])

            # Verify forward-compat user_version, recognized-rival filtering, and SQLite env hydration via lat_lon_key
            fwd_db = root / "fwd_20270101.sqlite"
            c_fwd = open_cloned_test_db(fwd_db)
            try:
                c_fwd.executemany(
                    "INSERT INTO vouchers (catalogNumber, species_standardized, decimalLatitude, decimalLongitude, recordedBy, recordNumber) VALUES (?, 'Packera aurea', ?, ?, 'J. Doe', '101');",
                    [("VHC_TYPE_1", 35.12345, -80.54321), ("VHC_SYN_1", 35.12345, -80.54321), ("VHC_AUT_1", 35.2, -80.5), ("VHC_FORMA_1", 35.2, -80.5)],
                )
                c_fwd.execute(
                    "INSERT INTO environmental_cache (lat_lon_key, catalogNumber, epa_l4_code, sgmc_lithology_class, is_azonal_lithology, fine_soil_ph) "
                    "VALUES ('35.12345_-80.54321', 'VHC_TYPE_1', '67f', 'Carbonate_Calcareous', 1, 7.3);"
                )
                c_fwd.executemany(
                    "INSERT INTO historical_infraspecific_concepts (concept_id, parent_species, canonical_concept, epithet_key, original_rank, current_taxonomic_status) VALUES (?, 'Packera aurea', ?, ?, 'var.', ?);",
                    [("packera_aurea__var_a", "Packera aurea var. a", "var_a", "Currently_Recognized_Variety"), ("packera_aurea__syn_b", "Packera aurea var. b", "syn_b", "Historical_Synonym")],
                )
                c_fwd.executemany(
                    "INSERT INTO voucher_historical_concepts (catalogNumber, concept_id, parent_species, canonical_concept, assignment_role, assignment_source, authority_tier, is_nomenclatural_type, is_superseded_by_specialist) VALUES (?, ?, 'Packera aurea', ?, ?, 'test', ?, ?, 0);",
                    [
                        ("VHC_TYPE_1", "packera_aurea__var_a", "Packera aurea var. a", "Candidate_Concept", "Tier_0_Type", 1),
                        ("VHC_SYN_1", "packera_aurea__syn_b", "Packera aurea var. b", "Candidate_Concept", "Tier_1_Gold", 0),
                        ("VHC_AUT_1", "packera_aurea__aut", "Packera aurea var. aurea", "Autonym_Control", "Tier_1_Gold", 0),
                        ("VHC_FORMA_1", "packera_aurea__var_a", "Packera aurea f. x", "Forma_Polymorphism", "Tier_0_Type", 1),
                    ],
                )
                c_fwd.execute("ALTER TABLE vouchers ADD COLUMN countryCode TEXT;")
                c_fwd.execute("PRAGMA user_version = 20270101;")
                c_fwd.commit()
            finally:
                c_fwd.close()
            c_reopen = get_db_connection(fwd_db, init_schema=True)
            try:
                self.assertEqual(int(c_reopen.execute("PRAGMA user_version;").fetchone()[0]), 20270101)
                self.assertIn("countryCode", {r[1] for r in c_reopen.execute("PRAGMA table_info(vouchers);").fetchall()})
            finally:
                c_reopen.close()
            _, _, _, rv_df = fetch_vhc_maps_and_rivals(fwd_db, confirmed_concept_ids=["packera_aurea__var_a"])
            rv_by_cat = dict(zip(rv_df["catalogNumber"], rv_df["is_recognized_rival"]))
            self.assertTrue(bool(rv_by_cat["VHC_TYPE_1"]))
            self.assertFalse(bool(rv_by_cat["VHC_SYN_1"]))
            hyd = hydrate_master_from_sqlite(pd.DataFrame([{"catalogNumber": "VHC_SYN_1", "decimalLatitude": 35.12345, "decimalLongitude": -80.54321}]), fwd_db)
            self.assertEqual(str(hyd.loc[0, "epa_l4_code"]), "67f")
            self.assertEqual(str(hyd.loc[0, "sgmc_lithology_class"]), "Carbonate_Calcareous")

    def test_wrapped_annotation_slips_respect_borders_and_determiner(self) -> None:
        with tempfile.TemporaryDirectory(prefix="fup_slips_") as td:
            out_png = Path(td) / "slips.png"
            entries = [
                {
                    "species_standardized": "Packera paupercula (Michx.) Á.Löve & D.Löve var. savannarum R.R.Kowal [comb. nov. ined.]",
                    "catalogNumber": "NCU00445855-LONG-BARCODE-991", "institutionCode": "NCU",
                    "original_taxon": "Packera paupercula var. appalachiana A.M.Mahoney",
                    "identifiedBy": "J. Brandon Fuller (ORCID 0000-0001-2345-6789)",
                    "dateIdentified": "2026-12-13",
                    "rationale": "Stage_6B_Historical: P=0.998, BF=412.5, d2=1.42, Within_Scale_Free_Envelope, EPA L4 67f Carbonate_Calcareous",
                },
                {
                    "species_standardized": "Packera sp. nov. [ined.: NCU00445611_5855_Putative_Novel_Lineage]",
                    "catalogNumber": "US01234567", "institutionCode": "US",
                    "original_taxon": "Packera paupercula", "identifiedBy": "J. Brandon Fuller",
                    "dateIdentified": "2026-12-13",
                    "rationale": "Phase_C2_Novel: P=0.995, BF=188.0, d2=0.89, Ungeoreferenced_Anchor_County (Wythe Co., Virginia)",
                },
            ]
            res = render_archival_annotation_slips_png(entries, out_png_path=out_png, dpi=300)
            self.assertEqual(res["n_pages"], 1)
            arr = np.asarray(Image.open(out_png).convert("RGB"))
            self.assertEqual(arr.shape[:2], (3300, 2550))
            dpi = 300
            margin_x, margin_y, gap_x, gap_y = int(0.45 * dpi), int(0.45 * dpi), int(0.20 * dpi), int(0.18 * dpi)
            slip_w = (2550 - 2 * margin_x - gap_x) // 2
            slip_h = (3300 - 2 * margin_y - 4 * gap_y) // 5
            for idx in range(2):
                r_i, c_i = divmod(idx, 2)
                x0, y0 = margin_x + c_i * (slip_w + gap_x), margin_y + r_i * (slip_h + gap_y)
                x1, y1 = x0 + slip_w, y0 + slip_h
                # Inside cream box, 20-px right & left inner buffer zones must hold zero dark text ink (RGB < 180)
                right_pad = arr[y0 + 5 : y1 - 5, x1 - 22 : x1 - 4]
                left_pad = arr[y0 + 5 : y1 - 5, x0 + 5 : x0 + 22]
                bot_pad = arr[y1 - 10 : y1 - 4, x0 + 5 : x1 - 5]
                self.assertFalse(bool(np.any(right_pad < 180)), f"Slip {idx} text bled into right padding")
                self.assertFalse(bool(np.any(left_pad < 180)), f"Slip {idx} text bled into left padding")
                self.assertFalse(bool(np.any(bot_pad < 180)), f"Slip {idx} text bled into bottom padding")
            # White page gutter between left & right columns must stay pure white
            gutter = arr[margin_y : margin_y + slip_h, margin_x + slip_w + 5 : margin_x + slip_w + gap_x - 5]
            self.assertTrue(bool(np.all(gutter > 245)), "Text spilled across center page gutter")

    @unittest.skipIf(not rscript_available(), "Warm-R disabled in --fast or Rscript unavailable")
    def test_end_to_end_conservative_recruitment_parity_sqlite_and_maps(self) -> None:
        fx = _build_synthetic_recruitment_fixture()
        with tempfile.TemporaryDirectory(prefix="fup_e2e_") as td:
            root = Path(td)
            src_run = root / "02_purified_genus"
            (src_run / "data" / "tables").mkdir(parents=True)
            fx["master_df"].to_csv(src_run / "data" / "tables" / "triage_queue.csv", index=False)

            db_p = root / "test_plantmatics.sqlite"
            conn = open_cloned_test_db(db_p)
            try:
                upsert_vouchers_records(conn, [
                    {
                        "catalogNumber": str(r["catalogNumber"]), "institutionCode": str(r["institutionCode"]),
                        "species_standardized": str(r["species_standardized"]), "species_raw": str(r["species_standardized"]),
                        "scientificName": str(r["species_standardized"]), "determiner_tier": str(r["determiner_tier"]),
                        "qc_status": "PASS",
                    }
                    for r in fx["master_df"].drop_duplicates(subset=["catalogNumber"]).to_dict(orient="records")
                ])
            finally:
                conn.close()

            def _warm_r_runner(script_p: Path, extra_args: Sequence[str], workers: int, allow_figs: bool = False) -> None:
                cmd_r = (
                    ["Rscript", "-e", "main_delimited_range_maps(commandArgs(trailingOnly = TRUE))", *extra_args]
                    if script_p.name == "step07_delimited_range_maps.R"
                    else ["Rscript", str(script_p), *extra_args]
                )
                res = run_warm_r_cmd(
                    cmd_r,
                    env={"PLANTMATICS_MAX_WORKERS": str(workers), "PACKERA_MAX_WORKERS": str(workers)},
                    stage_key="step07", skip_figures=not allow_figs,
                )
                self.assertEqual(res.returncode, 0, f"Warm-R failed ({script_p.name}):\n{res.stdout}\n{res.stderr}")

            out_w1, out_w4 = root / "out_w1", root / "out_w4"
            man1 = run_followup_recruitment_and_mapping(
                source_run_dir=src_run, out_dir=out_w1, db_path=db_p, workspace_root=PROJECT_ROOT,
                threads=1, skip_figures=not figures_enabled(), sync_tier_b_db=True,
                explicit_concepts=fx["concepts"], explicit_master_df=fx["master_df"],
                explicit_quarantine_df=fx["quar_df"], explicit_complex_peers_df=fx["comp_df"],
                explicit_rival_vhc_df=fx["rival_vhc_df"],
                r_exec_fn=lambda sp, ea: _warm_r_runner(sp, ea, 1, allow_figs=figures_enabled()),
            )
            man4 = run_followup_recruitment_and_mapping(
                source_run_dir=src_run, out_dir=out_w4, db_path=None, workspace_root=PROJECT_ROOT,
                threads=4, skip_figures=True, sync_tier_b_db=False,
                explicit_concepts=fx["concepts"], explicit_master_df=fx["master_df"],
                explicit_quarantine_df=fx["quar_df"], explicit_complex_peers_df=fx["comp_df"],
                explicit_rival_vhc_df=fx["rival_vhc_df"],
                r_exec_fn=lambda sp, ea: _warm_r_runner(sp, ea, 4, allow_figs=False),
            )

            q1 = pd.read_csv(out_w1 / "Delimited_Taxa_Annotation_Queue.csv")
            q4 = pd.read_csv(out_w4 / "Delimited_Taxa_Annotation_Queue.csv")
            pd.testing.assert_frame_equal(q1, q4, check_dtype=False)
            by_cat = {str(r["catalogNumber"]): r for r in q1.to_dict(orient="records")}

            # Rule 1: Infraspecific zero cross-species; species-rank caps Complex_Peer at Manual Review
            self.assertNotIn("HID_PEER_VAR_BLOCK", by_cat)
            self.assertEqual(by_cat["HID_PEER_GOLD"]["annotation_tier"], "Candidate_Paratype_Manual_Review")
            self.assertEqual(by_cat["HID_PEER_SILVER"]["annotation_tier"], "Candidate_Paratype_Manual_Review")
            self.assertIn("Cross_Species_Complex_Peer_Review", str(by_cat["HID_PEER_SILVER"]["review_reason"]))
            # Rule 2: Strict spatial + ecological AND gate; unsequenced disjuncts never High Confidence
            self.assertEqual(by_cat["HID_GOLD_PARENT"]["annotation_tier"], "High_Confidence_Annotation_Reassign")
            self.assertNotIn("HID_ECO_DISCORD_IN_HULL", by_cat)
            self.assertNotIn("HID_DISJ_SINGLE", by_cat)
            self.assertNotIn("HID_DISJ_CLIM_BAD_0", by_cat)
            self.assertEqual(by_cat["HID_DISJ_DEME_0"]["annotation_tier"], "Candidate_Paratype_Manual_Review")
            self.assertFalse(bool(by_cat["HID_DISJ_DEME_0"]["enter_verified_eoo"]))
            self.assertEqual(by_cat["HID_DISJ_DNA"]["annotation_tier"], "High_Confidence_Annotation_Reassign")
            self.assertTrue(bool(by_cat["HID_DISJ_DNA"]["enter_verified_eoo"]))
            # Rule 3: Ungeoreferenced outside anchor county dropped; azonal anchor-county & rival-variety downgraded
            self.assertNotIn("HID_COUNTY_OUTSIDE", by_cat)
            self.assertEqual(by_cat["HID_COUNTY_ANCHOR_OK"]["annotation_tier"], "Candidate_Paratype_Manual_Review")
            self.assertEqual(by_cat["HID_COUNTY_ANCHOR_OK"]["spatial_gate_status"], "Ungeoreferenced_Anchor_County")
            self.assertIn("Azonal_Specialist_Ungeoreferenced_Review", str(by_cat["HID_COUNTY_ANCHOR_OK"]["review_reason"]))
            self.assertFalse(bool(by_cat["HID_COUNTY_ANCHOR_OK"]["enter_verified_eoo"]))
            self.assertEqual(by_cat["HID_COUNTY_RIVAL_BLOCK"]["annotation_tier"], "Candidate_Paratype_Manual_Review")
            self.assertIn("Rival_Variety_Sympatric_County", str(by_cat["HID_COUNTY_RIVAL_BLOCK"]["review_reason"]))
            # Rule 4: Low-N (n = 2) exact EPA L4 + SGMC bedrock match only
            self.assertEqual(by_cat["HID_LOWN_EXACT"]["annotation_tier"], "High_Confidence_Annotation_Reassign")
            self.assertNotIn("HID_LOWN_DIFF_L4", by_cat)
            # Rule 5: Pre-discovery autonym allowed on unpublished novelty; post-pub autonym & rival variety protected
            self.assertNotIn("PARENT_HOLO_TYPE", by_cat)
            self.assertEqual(by_cat["HID_AUTONYM_GOLD"]["annotation_tier"], "High_Confidence_Annotation_Reassign")
            self.assertEqual(by_cat["HID_VAR_AUTONYM_GOLD"]["annotation_tier"], "Candidate_Paratype_Manual_Review")
            self.assertIn("Audit_Only_Gold_Conflict", str(by_cat["HID_VAR_AUTONYM_GOLD"]["review_reason"]))
            self.assertEqual(by_cat["HID_RIVAL_VAR_GOLD"]["annotation_tier"], "Candidate_Paratype_Manual_Review")
            self.assertIn("Audit_Only_Gold_Conflict", str(by_cat["HID_RIVAL_VAR_GOLD"]["review_reason"]))
            self.assertEqual(by_cat["HID_MIXED_SHEET"]["annotation_tier"], "Candidate_Paratype_Manual_Review")
            self.assertEqual(by_cat["QUAR_RECOVER"]["annotation_tier"], "High_Confidence_Annotation_Reassign")
            self.assertNotIn("QUAR_TAPH_BLOCK", by_cat)
            self.assertEqual(by_cat["HID_VAR_MATCH"]["annotation_tier"], "High_Confidence_Annotation_Reassign")
            self.assertEqual(by_cat["HID_S6A_MATCH"]["annotation_tier"], "High_Confidence_Annotation_Reassign")
            self.assertEqual(by_cat["HID_NOMORPH_DUP"]["annotation_tier"], "High_Confidence_Annotation_Reassign")
            self.assertEqual(by_cat["HID_NOMORPH_DUP"]["concept_id"], "nov_nomorph_1")

            # Verify Tier-A immutability, Tier-B upsert, default determiner, and sensitive GeoJSON rounding
            c_chk = sqlite3.connect(str(db_p))
            try:
                self.assertEqual(c_chk.execute("SELECT species_standardized FROM vouchers WHERE catalogNumber = 'HID_GOLD_PARENT';").fetchone()[0], "Packera aurea")
                self.assertIn("ined.", c_chk.execute("SELECT recommended_determination FROM curation_triage WHERE catalogNumber = 'HID_GOLD_PARENT';").fetchone()[0])
            finally:
                c_chk.close()
            dwc_df = pd.read_csv(out_w1 / "Symbiota_Delimited_Taxa_Annotations_DwC.csv")
            self.assertEqual(set(dwc_df["identifiedBy"].unique()), {"J. Brandon Fuller"})
            self.assertEqual(dict(zip(dwc_df["catalogNumber"], dwc_df["sciname"]))["HID_VAR_MATCH"], "Packera aurea var. fenicola")
            geo = json.loads((out_w1 / "Delimited_Taxa_Range_Features.geojson").read_text(encoding="utf-8"))
            var_pts = [f for f in geo["features"] if f["properties"].get("concept_id") == "packera_aurea__fenicola" and f["properties"].get("feature_kind") == "occurrence_point"]
            self.assertGreaterEqual(len(var_pts), 3)
            for vp in var_pts:
                self.assertTrue(vp["properties"]["locality_generalized"])
                self.assertEqual(vp["properties"]["county"], "")
            if figures_enabled():
                figs_d = out_w1 / "outputs" / "figures"
                self.assertTrue((figs_d / "Figure_Delimited_Taxa_Range_Atlas.png").is_file())
                self.assertTrue(bool(list(out_w1.glob("Archival_Annotation_Slips_Preview*.png"))))
                self.assertEqual(list(out_w1.rglob("*.pdf")), [])
            self.assertIn("NOV_ANC_00", set(dwc_df["catalogNumber"]))
            self.assertIn("NOMORPH_ANC_01", set(dwc_df["catalogNumber"]))
            self.assertEqual(int(man1["n_high_confidence"]), int(man4["n_high_confidence"]))


if __name__ == "__main__":
    unittest.main()
