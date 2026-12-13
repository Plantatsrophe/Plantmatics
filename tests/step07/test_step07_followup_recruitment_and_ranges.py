#!/usr/bin/env python3
"""Hermetic Warm-R & SQLite suite for Phase C3 follow-up voucher recruitment, ICN slips, and 300-DPI range maps."""

from __future__ import annotations

import json
import os
from pathlib import Path
import sys
import tempfile
import unittest
from typing import Any, Dict, List, Sequence

from fastapi.testclient import TestClient
import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from plantmatics.core.db.store.db import upsert_vouchers_records
from plantmatics.figures.shared.regenerate_run_figures import discover_regeneration_targets
from plantmatics.gui_backend.app import create_plantmatics_app
from plantmatics.pipeline.campaigns.recruit_and_map_delimited_taxa import (
    collect_delimited_taxa_concepts,
    run_followup_recruitment_and_mapping,
)
from plantmatics.pipeline.campaigns.step07_followup_gis_and_export import format_icn_slip_determination_label
from plantmatics.pipeline.campaigns.step07_phase_c_orchestrator import collect_stage6b_varieties_and_complexes
from tests._fixtures._r_session import figures_enabled, rscript_available, run_warm_r_cmd
from tests._fixtures._sqlite_test_fixtures import open_cloned_test_db


def _build_synthetic_recruitment_fixture() -> Dict[str, Any]:
    """Create a deterministic multi-taxon cohort testing all 7 post-delimitation recruitment invariants."""
    rng = np.random.default_rng(2026)
    rows: List[Dict[str, Any]] = []

    def _mk(
        cat: str, sp: str, pc1: float, pc2: float, ar: float, lat: Any, lon: Any,
        tier: str = "Tier_2_Silver", inst: str = "NCU", pid: int = 0, is_type: bool = False,
        reg: str = "Piedmont", eco: str = "granite_outcrop", ph: float = 5.2,
        st: str = "North Carolina", cty: str = "Rowan", exs: str = "", sens: bool = False,
        sub: str = "Confirmed_Conspecific",
    ) -> Dict[str, Any]:
        return {
            "catalogNumber": cat, "plant_individual_id": pid, "institutionCode": inst,
            "species_standardized": sp, "determiner_tier": tier, "is_type_specimen": is_type,
            "type_status": "Holotype" if is_type else "", "concept_synonymy_status": "Accepted",
            "PC1": round(pc1, 4), "PC2": round(pc2, 4), "aspect_ratio": round(ar, 4),
            "solidity": round(0.85 if pc1 < 2.0 else 0.52, 4), "is_calibrated_mm": True,
            "decimalLatitude": lat, "decimalLongitude": lon, "is_centroid_or_inst_coord": False,
            "is_sensitive_locality": sens, "regional_group": reg, "epa_l4_name": reg,
            "ecotype_regime": eco, "fine_soil_ph": ph, "elevation_m": 210.0 if pc1 < 2.0 else 480.0,
            "bio1_temp_mean": 15.0 if pc1 < 2.0 else 12.2, "stateProvince": st, "county": cty,
            "exsiccatae_key": exs or f"EXS_{cat}", "recordedBy": f"Coll_{cat}", "recordNumber": cat,
            "taxonomic_treatment_subtype": sub,
        }

    # Parent sensu stricto (Packera aurea, n=26) centered at (0, 0, ar=1.2)
    for i in range(26):
        rows.append(_mk(
            f"PAR_SS_{i:02d}", "Packera aurea",
            float(rng.normal(0.0, 0.35)), float(rng.normal(0.0, 0.35)), float(rng.normal(1.2, 0.12)),
            35.2 + 0.08 * (i % 5), -80.4 - 0.08 * (i // 5),
            reg="Piedmont_Matrix", eco="alluvial_matrix", ph=6.5,
        ))
    # Complex peer (Packera obovata, n=8)
    for i in range(8):
        rows.append(_mk(
            f"PEER_SS_{i:02d}", "Packera obovata",
            float(rng.normal(-1.8, 0.35)), float(rng.normal(-1.2, 0.35)), float(rng.normal(1.0, 0.12)),
            35.5 + 0.06 * i, -80.8 - 0.05 * i, reg="Piedmont_Matrix", eco="calcareous_matrix", ph=7.1,
        ))

    # Taxon 1: Phase C2 Novel Species (6 tight seed anchors around 35.0 N, -81.0 W, ~5-12 km spacing)
    nov_coords = [(35.00, -81.00), (35.04, -81.03), (35.08, -81.01), (35.02, -80.96), (35.06, -80.98), (35.05, -81.05)]
    nov_anc_cats: List[str] = []
    for i, (la, lo) in enumerate(nov_coords):
        cn = f"NOV_ANC_{i:02d}"
        nov_anc_cats.append(cn)
        rows.append(_mk(
            cn, "Packera sp. nov.", 6.0 + float(rng.normal(0, 0.25)), 5.0 + float(rng.normal(0, 0.25)),
            2.9 + float(rng.normal(0, 0.08)), la, lo, tier="Tier_2_Silver", reg="Carolina_Flatrock", eco="granite_outcrop", ph=4.8,
        ))

    # Hidden misfiled parent/peer/quarantine sheets targeting Taxon 1:
    # 1. Pre-split lumped parent Tier_1_Gold -> MUST promote to High_Confidence_Annotation_Reassign
    rows.append(_mk("HID_GOLD_PARENT", "Packera aurea", 6.1, 5.1, 2.95, 35.03, -81.02, tier="Tier_1_Gold", inst="NCU", reg="Carolina_Flatrock", eco="granite_outcrop", ph=4.9))
    # 2. Explicit post-pub autonym Tier_1_Gold -> MUST route to Audit_Only_Gold_Conflict
    rows.append(_mk("HID_AUTONYM_GOLD", "Packera aurea", 6.05, 5.05, 2.92, 35.04, -81.01, tier="Tier_1_Gold", inst="GH", reg="Carolina_Flatrock", eco="granite_outcrop", ph=4.8))
    # 3. Cross-species complex peer Tier_1_Gold -> MUST route to Audit_Only_Gold_Conflict
    rows.append(_mk("HID_PEER_GOLD", "Packera obovata", 6.02, 4.98, 2.88, 35.05, -81.00, tier="Tier_1_Gold", inst="NY", reg="Carolina_Flatrock", eco="granite_outcrop", ph=4.9))
    # 4. Ungeoreferenced pre-GPS county-only parent sheet -> MUST promote as Ungeoreferenced_County_Only
    rows.append(_mk("HID_COUNTY_ONLY", "Packera aurea", 6.08, 4.95, 2.91, np.nan, np.nan, tier="Tier_3_Bronze", inst="UNC", reg="", eco="granite_outcrop", ph=4.8, st="North Carolina", cty="Wake"))
    # 5. Homotypic parent type with matching morphology -> MUST remain 100% IMMUNE
    rows.append(_mk("PARENT_HOLO_TYPE", "Packera aurea", 6.04, 5.02, 2.90, 35.03, -81.01, tier="Tier_0_Type", is_type=True, reg="Carolina_Flatrock", eco="granite_outcrop", ph=4.8))
    # 6. Mixed-mount sheet (ramet 1 matches novel, ramet 2 matches parent) -> MUST route to Mixed_Mount_Partial_Annotation
    rows.append(_mk("HID_MIXED_SHEET", "Packera aurea", 6.06, 5.04, 2.93, 35.02, -81.00, pid=1, inst="DUKE", reg="Carolina_Flatrock", eco="granite_outcrop", ph=4.8))
    rows.append(_mk("HID_MIXED_SHEET", "Packera aurea", 0.05, -0.05, 1.18, 35.02, -81.00, pid=2, inst="DUKE", reg="Carolina_Flatrock", eco="granite_outcrop", ph=4.8))
    # 7. Single uncorroborated distant disjunct outlier (~520 km SW in GA, distinct ecoregion) -> MUST route to Disjunct_Range_Extension_Review
    rows.append(_mk("HID_DISJ_SINGLE", "Packera aurea", 6.03, 4.99, 2.90, 31.20, -84.20, inst="GA", reg="Southern_Coastal_Plain", eco="sand_matrix", ph=4.9, st="Georgia", cty="Baker"))
    # 8. Corroborated disjunct deme (3 independent gatherings ~420 km NE in VA) -> MUST promote as Corroborated_Disjunct_Deme
    for j, (la_d, lo_d) in enumerate([(38.40, -78.80), (38.42, -78.82), (38.39, -78.79)]):
        rows.append(_mk(
            f"HID_DISJ_DEME_{j}", "Packera aurea", 6.05 + 0.02 * j, 5.01 - 0.02 * j, 2.91,
            la_d, lo_d, inst="VPI", reg="Blue_Ridge_Outcrop", eco="granite_outcrop", ph=4.8,
            st="Virginia", cty="Rockingham", exs=f"VA_GATH_{j}",
        ))

    # Taxon 2: Stage 6B Resurrected Historical Variety (N = 3 anchors -> triggers N < 5 ecoregion_substrate_envelope fallback)
    var_anc_cats = ["VAR_TYPE_01", "VAR_ANC_02", "VAR_ANC_03"]
    for i, cn in enumerate(var_anc_cats):
        rows.append(_mk(
            cn, "Packera aurea", -5.5 + 0.15 * i, 5.5 - 0.12 * i, 0.55 + 0.02 * i,
            36.10 + 0.04 * i, -82.10 - 0.04 * i, tier="Tier_0_Type" if i == 0 else "Tier_1_Gold",
            is_type=(i == 0), reg="Blue_Ridge_Fen", eco="mafic_fen", ph=6.8, sens=True,
        ))
    rows.append(_mk("HID_VAR_MATCH", "Packera aurea", -5.45, 5.48, 0.56, 36.12, -82.12, inst="NCU", reg="Blue_Ridge_Fen", eco="mafic_fen", ph=6.8))

    # Taxon 3: Stage 6A Untypified Segregate (4 anchors)
    s6a_anc_cats = [f"S6A_ANC_{i}" for i in range(4)]
    for i, cn in enumerate(s6a_anc_cats):
        rows.append(_mk(
            cn, "Packera aurea", 0.1 + 0.1 * i, -6.0 + 0.1 * i, 2.1 + 0.05 * i,
            34.4 + 0.05 * i, -79.5 - 0.05 * i, reg="Sandhills_Seep", eco="acid_seep", ph=4.4,
        ))
    rows.append(_mk("HID_S6A_MATCH", "Packera aurea", 0.15, -5.95, 2.12, 34.43, -79.52, inst="USCH", reg="Sandhills_Seep", eco="acid_seep", ph=4.4))

    # Non-taphonomic quarantine row (recovered!) + Taphonomic_Artifact row (excluded!)
    quar_df = pd.DataFrame([
        _mk("QUAR_RECOVER", "Packera aurea", 6.07, 5.01, 2.94, 35.03, -81.04, inst="NCU", reg="Carolina_Flatrock", eco="granite_outcrop", ph=4.8, sub="Misidentification_Exclude_Ambiguous"),
        _mk("QUAR_TAPH_BLOCK", "Packera aurea", 6.09, 5.03, 2.95, 35.03, -81.03, inst="NCU", reg="Carolina_Flatrock", eco="granite_outcrop", ph=4.8, sub="Taphonomic_Artifact"),
    ])

    concepts = [
        {
            "concept_id": "nov_flatrock_01", "source_stage": "Phase_C2_Novel",
            "target_taxon_label": "nov_flatrock_01", "formal_or_provisional_name": "Packera sp. nov. [ined.: nov_flatrock_01]",
            "parent_species": "Packera aurea", "taxonomic_verdict": "Recommended_New_Species",
            "is_published_name": False, "nomenclatural_action_needed": "New_Taxon_Description_Required",
            "anchor_catalog_numbers": ";".join(nov_anc_cats), "type_catalog_numbers": "",
            "post_pub_autonym_catalog_numbers": "HID_AUTONYM_GOLD", "entity_cytotype": "",
            "protologue_ecoregions": "Carolina_Flatrock", "complex_peer_species": "Packera obovata",
        },
        {
            "concept_id": "packera_aurea__fenicola", "source_stage": "Stage_6B_Historical",
            "target_taxon_label": "Packera aurea var. fenicola", "formal_or_provisional_name": "Packera aurea var. fenicola",
            "parent_species": "Packera aurea", "taxonomic_verdict": "Resurrect_as_Valid_Variety",
            "is_published_name": True, "nomenclatural_action_needed": "None",
            "anchor_catalog_numbers": ";".join(var_anc_cats), "type_catalog_numbers": "VAR_TYPE_01",
            "post_pub_autonym_catalog_numbers": "", "entity_cytotype": "",
            "protologue_ecoregions": "Blue_Ridge_Fen", "complex_peer_species": "",
        },
        {
            "concept_id": "stage6a__packera_aurea__sandhills_seep", "source_stage": "Stage_6A_Untypified",
            "target_taxon_label": "Sandhills_Seep_Lineage",
            "formal_or_provisional_name": "Packera aurea [untypified segregate: Sandhills_Seep_Lineage, ined.]",
            "parent_species": "Packera aurea", "taxonomic_verdict": "Formal_Subspecies_or_Variety",
            "is_published_name": False, "nomenclatural_action_needed": "Untypified_Lineage_Needs_Description",
            "anchor_catalog_numbers": ";".join(s6a_anc_cats), "type_catalog_numbers": "",
            "post_pub_autonym_catalog_numbers": "", "entity_cytotype": "",
            "protologue_ecoregions": "Sandhills_Seep", "complex_peer_species": "",
        },
    ]
    comp_df = pd.DataFrame([
        {"species_standardized": "Packera aurea", "consensus_complex_id": 1},
        {"species_standardized": "Packera obovata", "consensus_complex_id": 1},
    ])
    return {"master_df": pd.DataFrame(rows), "quar_df": quar_df, "concepts": concepts, "comp_df": comp_df}


class TestFollowupRecruitmentAndRanges(unittest.TestCase):
    """Verify post-delimitation recruitment, scale-free disjunction gating, ICN slips, GeoJSON, and 300-DPI maps."""

    def test_icn_slip_labels_and_stage6b_handoff_collectors(self) -> None:
        self.assertEqual(
            format_icn_slip_determination_label({
                "source_stage": "Stage_6B_Historical", "is_published_name": True,
                "formal_or_provisional_name": "Packera paupercula var. savannarum R.R.Kowal", "nomenclatural_action_needed": "Existing_Packera_Comb_Available",
            }),
            "Packera paupercula var. savannarum R.R.Kowal",
        )
        self.assertIn(
            "[comb. nov. ined.]",
            format_icn_slip_determination_label({
                "source_stage": "Stage_6B_Historical", "is_published_name": True,
                "formal_or_provisional_name": "Packera aurea var. minor", "nomenclatural_action_needed": "Requires_Packera_Comb_Nov",
            }),
        )
        self.assertIn(
            "sp. nov. [ined.:",
            format_icn_slip_determination_label({
                "source_stage": "Phase_C2_Novel", "is_published_name": False,
                "concept_id": "nov_01", "parent_species": "Packera dubia", "taxonomic_verdict": "Candidate_New_Species_Pending_DNA",
            }),
        )
        self.assertIn(
            "[untypified segregate:",
            format_icn_slip_determination_label({
                "source_stage": "Stage_6A_Untypified", "is_published_name": False,
                "target_taxon_label": "Piedmont_Lineage", "parent_species": "Packera dubia",
            }),
        )

        with tempfile.TemporaryDirectory(prefix="fup_collect_") as td:
            root = Path(td)
            s6_rep = root / "Packera_aurea" / "06_lineage_diagnosability" / "outputs" / "reports"
            s6_tbl = root / "Packera_aurea" / "06_lineage_diagnosability" / "data" / "tables"
            nov_d = root / "08_novel_taxa_evaluation"
            for d in (s6_rep, s6_tbl, nov_d):
                d.mkdir(parents=True, exist_ok=True)
            pd.DataFrame([
                {
                    "concept_id": "packera_aurea__var_a", "parent_species": "Packera aurea",
                    "canonical_concept": "Senecio aureus var. a", "recommended_packera_var_name": "Packera aurea var. a",
                    "taxonomic_verdict": "Resurrect_as_Valid_Variety", "merged_into_priority_concept": "", "nomenclatural_action_needed": "None",
                },
                {
                    "concept_id": "packera_aurea__syn_b", "parent_species": "Packera aurea",
                    "canonical_concept": "Senecio aureus var. b", "recommended_packera_var_name": "Packera aurea var. b",
                    "taxonomic_verdict": "Retain_in_Synonymy", "merged_into_priority_concept": "", "nomenclatural_action_needed": "None",
                },
            ]).to_csv(s6_rep / "historical_infraspecific_audit.csv", index=False)
            pd.DataFrame([
                {"catalogNumber": "VAR_A_1", "recommended_infraspecific_taxon": "Packera aurea var. a"},
                {"catalogNumber": "VAR_A_2", "recommended_infraspecific_taxon": "Packera aurea var. a"},
            ]).to_csv(s6_rep / "curatorial_infraspecific_determinations.csv", index=False)
            pd.DataFrame([
                {"candidate_lineage": "Untyp_Lin_1", "recommended_rank": "Distinct_Species_Candidate", "available_basionym": "None_Matched (Untypified_Lineage)"},
            ]).to_csv(s6_rep / "candidate_lineage_diagnosability.csv", index=False)
            pd.DataFrame([
                {"catalogNumber": "U1", "candidate_lineage": "Untyp_Lin_1"},
                {"catalogNumber": "U2", "candidate_lineage": "Untyp_Lin_1"},
            ]).to_csv(s6_tbl / "triage_queue.csv", index=False)
            pd.DataFrame([
                {"novel_entity_id": "nov_pend_1", "recommended_rank": "Candidate_New_Species_Pending_DNA", "target_parent_or_sister": "Packera aurea", "matched_confirmed_variety": ""},
                {"novel_entity_id": "nov_match_var", "recommended_rank": "Matches_Confirmed_Variety", "target_parent_or_sister": "Packera aurea", "matched_confirmed_variety": "Packera aurea var. a"},
            ]).to_csv(nov_d / "Novel_Taxa_Consensus_Summary.csv", index=False)
            pd.DataFrame([
                {"novel_entity_id": "nov_pend_1", "catalogNumber": "NP1"},
                {"novel_entity_id": "nov_pend_1", "catalogNumber": "NP2"},
                {"novel_entity_id": "nov_match_var", "catalogNumber": "VAR_A_3"},
            ]).to_csv(nov_d / "Novel_Taxa_Voucher_Details.csv", index=False)

            # Verify fixed Stage 6B handoff collector reads curatorial_infraspecific_determinations.csv
            s6b_df, _ = collect_stage6b_varieties_and_complexes(root, root)
            self.assertEqual(sorted(s6b_df["catalogNumber"].tolist()), ["VAR_A_1", "VAR_A_2"])

            # Verify unified collector picks up Stage 6B, Stage 6A untypified, Phase C2 pending-DNA, merges Matches_Confirmed_Variety,
            # and reads real SQLite voucher_historical_concepts (is_nomenclatural_type) cleanly
            vhc_db = root / "vhc_schema_check.sqlite"
            c_vhc = open_cloned_test_db(vhc_db)
            try:
                c_vhc.executemany(
                    "INSERT INTO vouchers (catalogNumber, species_standardized) VALUES (?, 'Packera aurea');",
                    [("VHC_TYPE_1",), ("VHC_AUT_1",), ("VHC_HOM_1",), ("VHC_FORMA_1",)],
                )
                c_vhc.executemany(
                    "INSERT INTO voucher_historical_concepts "
                    "(catalogNumber, concept_id, parent_species, canonical_concept, assignment_role, assignment_source, authority_tier, is_nomenclatural_type, is_superseded_by_specialist) "
                    "VALUES (?, ?, ?, ?, ?, 'test', ?, ?, 0);",
                    [
                        ("VHC_TYPE_1", "packera_aurea__var_a", "Packera aurea", "Packera aurea var. a", "Candidate_Concept", "Tier_0_Type", 1),
                        ("VHC_AUT_1", "packera_aurea__aut", "Packera aurea", "Packera aurea var. aurea", "Autonym_Control", "Tier_1_Gold", 0),
                        ("VHC_HOM_1", "packera_aurea__hom", "Packera aurea", "Packera aurea", "Homotypic_Parent_Type", "Tier_0_Type", 1),
                        ("VHC_FORMA_1", "packera_aurea__var_a", "Packera aurea", "Packera aurea f. x", "Forma_Polymorphism", "Tier_0_Type", 1),
                    ],
                )
                c_vhc.commit()
            finally:
                c_vhc.close()
            concepts = collect_delimited_taxa_concepts(parent_dir=root, db_path=vhc_db)
            by_id = {c["concept_id"]: c for c in concepts}
            self.assertEqual(set(by_id.keys()), {"packera_aurea__var_a", "stage6a__packera_aurea__untyp_lin_1", "nov_pend_1"})
            self.assertIn("VAR_A_3", by_id["packera_aurea__var_a"]["anchor_catalog_numbers"])
            self.assertIn("VHC_TYPE_1", by_id["packera_aurea__var_a"]["type_catalog_numbers"])
            self.assertNotIn("VHC_FORMA_1", by_id["packera_aurea__var_a"]["anchor_catalog_numbers"])
            self.assertIn("VHC_AUT_1", by_id["packera_aurea__var_a"]["post_pub_autonym_catalog_numbers"])
            self.assertIn("VHC_HOM_1", by_id["packera_aurea__var_a"]["post_pub_autonym_catalog_numbers"])

            # Verify regenerate_run_figures target discovery finds followup buckets
            fup_d = root / "09_followup_annotation_and_ranges"
            fup_d.mkdir()
            (fup_d / "followup_recruitment_manifest.json").write_text("{}", encoding="utf-8")
            tgts = discover_regeneration_targets(parent_dir=root)
            self.assertIn(fup_d.resolve(), tgts["followup_ranges"])

    @unittest.skipIf(not rscript_available(), "Warm-R disabled in --fast or Rscript unavailable")
    def test_end_to_end_recruitment_scale_free_gate_parity_sqlite_api_and_maps(self) -> None:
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
                if script_p.name == "step07_delimited_range_maps.R":
                    cmd_r = ["Rscript", "-e", "main_delimited_range_maps(commandArgs(trailingOnly = TRUE))", *extra_args]
                else:
                    cmd_r = ["Rscript", str(script_p), *extra_args]
                res = run_warm_r_cmd(
                    cmd_r,
                    env={"PLANTMATICS_MAX_WORKERS": str(workers)},
                    stage_key="step07",
                    skip_figures=not allow_figs,
                )
                self.assertEqual(res.returncode, 0, f"Warm-R failed ({script_p.name}):\n{res.stdout}\n{res.stderr}")

            out_w1 = root / "out_w1"
            out_w4 = root / "out_w4"
            man1 = run_followup_recruitment_and_mapping(
                source_run_dir=src_run, out_dir=out_w1, db_path=db_p, workspace_root=PROJECT_ROOT,
                threads=1, skip_figures=not figures_enabled(), sync_tier_b_db=True,
                explicit_concepts=fx["concepts"], explicit_master_df=fx["master_df"],
                explicit_quarantine_df=fx["quar_df"], explicit_complex_peers_df=fx["comp_df"],
                r_exec_fn=lambda sp, ea: _warm_r_runner(sp, ea, 1, allow_figs=figures_enabled()),
            )
            man4 = run_followup_recruitment_and_mapping(
                source_run_dir=src_run, out_dir=out_w4, db_path=None, workspace_root=PROJECT_ROOT,
                threads=4, skip_figures=True, sync_tier_b_db=False,
                explicit_concepts=fx["concepts"], explicit_master_df=fx["master_df"],
                explicit_quarantine_df=fx["quar_df"], explicit_complex_peers_df=fx["comp_df"],
                r_exec_fn=lambda sp, ea: _warm_r_runner(sp, ea, 4, allow_figs=False),
            )

            q1 = pd.read_csv(out_w1 / "Delimited_Taxa_Annotation_Queue.csv")
            q4 = pd.read_csv(out_w4 / "Delimited_Taxa_Annotation_Queue.csv")
            # Bit-exact 1-vs-4 worker parity on recruitment queue
            pd.testing.assert_frame_equal(q1, q4, check_dtype=False)

            by_cat = {str(r["catalogNumber"]): r for r in q1.to_dict(orient="records")}
            # 1. Pre-split lumped parent Tier_1_Gold promoted; autonym & cross-species Gold locked to Audit_Only_Gold_Conflict
            self.assertEqual(by_cat["HID_GOLD_PARENT"]["annotation_tier"], "High_Confidence_Annotation_Reassign")
            self.assertEqual(by_cat["HID_AUTONYM_GOLD"]["annotation_tier"], "Candidate_Paratype_Manual_Review")
            self.assertIn("Audit_Only_Gold_Conflict", str(by_cat["HID_AUTONYM_GOLD"]["review_reason"]))
            self.assertEqual(by_cat["HID_PEER_GOLD"]["annotation_tier"], "Candidate_Paratype_Manual_Review")
            self.assertIn("Audit_Only_Gold_Conflict", str(by_cat["HID_PEER_GOLD"]["review_reason"]))
            # 2. Ungeoreferenced county-only sheet recruited; homotypic type 100% immune
            self.assertEqual(by_cat["HID_COUNTY_ONLY"]["annotation_tier"], "High_Confidence_Annotation_Reassign")
            self.assertEqual(by_cat["HID_COUNTY_ONLY"]["spatial_gate_status"], "Ungeoreferenced_County_Only")
            self.assertNotIn("PARENT_HOLO_TYPE", by_cat)
            # 3. Mixed mount isolated; non-taphonomic quarantine recovered; taphonomic artifact blocked
            self.assertEqual(by_cat["HID_MIXED_SHEET"]["annotation_tier"], "Candidate_Paratype_Manual_Review")
            self.assertEqual(by_cat["HID_MIXED_SHEET"]["multiramet_sheet_status"], "Mixed_Mount_Partial_Annotation")
            self.assertEqual(by_cat["QUAR_RECOVER"]["annotation_tier"], "High_Confidence_Annotation_Reassign")
            self.assertNotIn("QUAR_TAPH_BLOCK", by_cat)
            # 4. Scale-free disjunction gate: uncorroborated single outlier -> Disjunct_Range_Extension_Review; 3-gathering deme -> promoted
            self.assertEqual(by_cat["HID_DISJ_SINGLE"]["annotation_tier"], "Candidate_Paratype_Manual_Review")
            self.assertIn("Disjunct_Range_Extension_Review", str(by_cat["HID_DISJ_SINGLE"]["review_reason"]))
            self.assertFalse(bool(by_cat["HID_DISJ_SINGLE"]["enter_verified_eoo"]))
            self.assertEqual(by_cat["HID_DISJ_DEME_0"]["annotation_tier"], "High_Confidence_Annotation_Reassign")
            self.assertEqual(by_cat["HID_DISJ_DEME_0"]["spatial_gate_status"], "Corroborated_Disjunct_Deme")
            self.assertTrue(bool(by_cat["HID_DISJ_DEME_0"]["enter_verified_eoo"]))
            # 5. Narrow endemic Stage 6B (N=3 < 5) uses ecoregion_substrate_envelope fallback & Stage 6A untypified recruits cleanly
            self.assertEqual(by_cat["HID_VAR_MATCH"]["annotation_tier"], "High_Confidence_Annotation_Reassign")
            self.assertEqual(by_cat["HID_VAR_MATCH"]["spatial_gate_mode"], "ecoregion_substrate_envelope")
            self.assertEqual(by_cat["HID_S6A_MATCH"]["annotation_tier"], "High_Confidence_Annotation_Reassign")

            # 6. Tier B curation_triage updated while Tier A vouchers stayed 100% immutable
            import sqlite3
            c_chk = sqlite3.connect(str(db_p))
            try:
                tier_a_sp = c_chk.execute("SELECT species_standardized FROM vouchers WHERE catalogNumber = 'HID_GOLD_PARENT';").fetchone()[0]
                tier_b_rec = c_chk.execute("SELECT recommended_determination FROM curation_triage WHERE catalogNumber = 'HID_GOLD_PARENT';").fetchone()[0]
            finally:
                c_chk.close()
            self.assertEqual(tier_a_sp, "Packera aurea")
            self.assertIn("ined.", tier_b_rec)

            # 7. Purified key, Symbiota DwC ICN labels, and GeoJSON 0.1-deg locality redaction on sensitive taxon
            self.assertTrue((out_w1 / "Purified_Delimited_Taxa_Key.md").is_file())
            dwc_df = pd.read_csv(out_w1 / "Symbiota_Delimited_Taxa_Annotations_DwC.csv")
            dwc_by_cat = dict(zip(dwc_df["catalogNumber"], dwc_df["sciname"]))
            self.assertEqual(dwc_by_cat["HID_VAR_MATCH"], "Packera aurea var. fenicola")
            self.assertIn("ined.", dwc_by_cat["HID_GOLD_PARENT"])
            self.assertIn("untypified segregate", dwc_by_cat["HID_S6A_MATCH"])

            geo = json.loads((out_w1 / "Delimited_Taxa_Range_Features.geojson").read_text(encoding="utf-8"))
            self.assertEqual(geo["type"], "FeatureCollection")
            var_pts = [f for f in geo["features"] if f["properties"].get("concept_id") == "packera_aurea__fenicola" and f["properties"].get("feature_kind") == "occurrence_point"]
            self.assertTrue(len(var_pts) >= 3)
            for vp in var_pts:
                self.assertTrue(vp["properties"]["locality_generalized"])
                self.assertEqual(vp["properties"]["county"], "")
                lo_g, la_g = vp["geometry"]["coordinates"]
                self.assertAlmostEqual(lo_g, round(lo_g, 1), places=6)
                self.assertAlmostEqual(la_g, round(la_g, 1), places=6)

            # 8. FastAPI /api/v2/curation/followup-annotations serves queue + IUCN + GeoJSON cleanly
            app = create_plantmatics_app(workspace_root=root, db_path=db_p)
            client = TestClient(app)
            resp = client.get("/api/v2/curation/followup-annotations", params={"followup_dir": str(out_w1)})
            self.assertEqual(resp.status_code, 200)
            payload = resp.json()
            self.assertTrue(payload["available"])
            self.assertEqual(len(payload["iucn_summary"]), 3)
            self.assertGreaterEqual(len(payload["annotation_queue"]), 8)

            # 9. When figures enabled, verify 300-DPI PNG range plates + atlas + slips and ZERO PDFs
            if figures_enabled():
                figs_d = out_w1 / "outputs" / "figures"
                pngs = sorted(figs_d.glob("*.png"))
                self.assertGreaterEqual(len(pngs), 4)
                self.assertTrue((figs_d / "Figure_Delimited_Taxa_Range_Atlas.png").is_file())
                self.assertTrue((out_w1 / "Archival_Annotation_Slips_Preview.png").is_file())
                for pp in [*pngs, out_w1 / "Archival_Annotation_Slips_Preview.png"]:
                    self.assertEqual(pp.read_bytes()[:4], b"\x89PNG")
                self.assertEqual(list(out_w1.rglob("*.pdf")), [])
            self.assertGreaterEqual(int(man1["n_high_confidence"]), 6)
            self.assertEqual(int(man1["n_high_confidence"]), int(man4["n_high_confidence"]))


if __name__ == "__main__":
    unittest.main()
