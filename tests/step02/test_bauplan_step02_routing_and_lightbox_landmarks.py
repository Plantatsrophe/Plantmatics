"""Phase C unit & integration tests: Bauplan Step 02 routing, dynamic 4-Gate audit, TPS landmarks, & bench traits."""

from __future__ import annotations

import csv
import importlib
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd

from plantmatics.core.config.bauplan_registry import list_bauplan_profiles
from plantmatics.core.db.store.db import get_db_connection
from plantmatics.gui_backend.curation_service import record_curatorial_action_safe
from plantmatics.vision.morphology.step02_bauplan_router import (
    execute_byo_or_micro_step02,
    parse_tps_landmarks_file,
    resolve_step02_bauplan_execution_plan,
    write_tps_landmarks_file,
)
from plantmatics.vision.rescore_and_audit.trait_audit_gates_stats import audit_dynamic_study_traits


class TestBauplanStep02RoutingAndLightboxLandmarks(unittest.TestCase):
    def test_all_12_bauplans_route_cleanly_without_asteraceae_leakage(self) -> None:
        profiles = list_bauplan_profiles()
        self.assertEqual(len(profiles), 12)
        for prof in profiles:
            plan = resolve_step02_bauplan_execution_plan(
                bauplan_id=prof.bauplan_id,
                target_genus="Quercus" if prof.bauplan_id != "herb_rosette_cauline" else "Plantago",
                target_family="Fagaceae" if prof.bauplan_id != "herb_rosette_cauline" else "Plantaginaceae",
            )
            self.assertEqual(plan["bauplan_id"], prof.bauplan_id)
            self.assertFalse(plan["run_asteraceae_capitula"], f"Non-Asteraceae leaked capitula on {prof.bauplan_id}")

        # Canonical Packera rosette retains full Asteraceae capitula + rosette crown readout
        packera_plan = resolve_step02_bauplan_execution_plan(
            bauplan_id="herb_rosette_cauline",
            target_genus="Packera",
            target_family="Asteraceae",
        )
        self.assertEqual(packera_plan["route_track"], "rosette_cauline_full")
        self.assertTrue(packera_plan["run_asteraceae_capitula"])
        self.assertTrue(packera_plan["run_rosette_crown"])

        # Woody oak skips rosette crown and Asteraceae capitula
        oak_plan = resolve_step02_bauplan_execution_plan(
            bauplan_id="woody_simple_branch",
            target_genus="Quercus",
            target_family="Fagaceae",
        )
        self.assertEqual(oak_plan["route_track"], "foliar_non_rosette")
        self.assertFalse(oak_plan["run_rosette_crown"])
        self.assertFalse(oak_plan["run_asteraceae_capitula"])
        self.assertEqual(oak_plan["default_leaf_zone"], "sun_leaf")

        # Fern routes to micro-organ + sidecar track
        fern_plan = resolve_step02_bauplan_execution_plan(
            bauplan_id="lycophyte_monilophyte_frond",
            target_genus="Asplenium",
            target_family="Aspleniaceae",
        )
        self.assertEqual(fern_plan["route_track"], "micro_organ_and_sidecar")
        self.assertFalse(fern_plan["run_lm3"])
        self.assertEqual(fern_plan["default_leaf_zone"], "fertile_frond")

    def test_byo_passthrough_skips_lm3_and_ingests_csv_plus_tps_landmarks(self) -> None:
        step02_mod = importlib.import_module("plantmatics.pipeline.cli.02_segment_and_extract")
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            db_p = root / "study.sqlite"
            get_db_connection(db_p, init_schema=True).close()

            v_csv = root / "vouchers.csv"
            with v_csv.open("w", encoding="utf-8", newline="") as fh:
                w = csv.writer(fh)
                w.writerow(["catalogNumber", "image_path", "species_standardized"])
                w.writerow(["ASP001", "", "Asplenium trichomanes"])
                w.writerow(["ASP002", "", "Asplenium platyneuron"])

            byo_csv = root / "fern_bench.csv"
            with byo_csv.open("w", encoding="utf-8", newline="") as fh:
                w = csv.writer(fh)
                w.writerow(["catalogNumber", "sorus_length_mm", "pinna_pairs_count"])
                w.writerow(["ASP001", "1.45", "18"])
                w.writerow(["ASP002", "2.80", "32"])

            tps_p = root / "fern_landmarks.tps"
            write_tps_landmarks_file(
                [
                    {"catalogNumber": "ASP001", "landmarks": [[10, 20], [50, 20], [30, 60]], "scale_mm_per_px": 0.1},
                    {"catalogNumber": "ASP002", "landmarks": [[12, 18], [58, 22], [35, 72]], "scale_mm_per_px": 0.1},
                ],
                tps_p,
            )
            parsed = parse_tps_landmarks_file(tps_p)
            self.assertEqual(len(parsed), 2)
            self.assertEqual(parsed[0]["n_landmarks"], 3)

            pipe = step02_mod.SegmentAndExtractPipeline(
                vouchers_csv=v_csv,
                model_weights=root / "unused.onnx",
                output_dir=root / "out_data",
                device="cpu",
                db_path=db_p,
                bauplan_id="lycophyte_monilophyte_frond",
                byo_traits_csv=byo_csv,
                byo_landmarks_tps=tps_p,
                active_plugins=["fern_sorus_sidecar_v1"],
            )
            with patch.object(step02_mod, "execute_native_machine3", side_effect=AssertionError("LM3 must not execute on BYO passthrough")):
                ext_df, fail_df = pipe.run()
            self.assertEqual(len(ext_df), 2)
            self.assertEqual(len(fail_df), 0)
            self.assertEqual(set(ext_df["leaf_zone"]), {"fertile_frond"})
            self.assertTrue(ext_df["capitula_count"].isna().all())

            summary = json.loads((pipe.tables_dir / "step02_bauplan_routing_summary.json").read_text(encoding="utf-8"))
            self.assertFalse(summary["lm3_executed"])
            self.assertFalse(summary["asteraceae_capitula_executed"])
            self.assertEqual(summary["n_bench_trait_records"], 4)
            self.assertEqual(summary["n_tps_landmark_specimens"], 2)

            conn = get_db_connection(db_p)
            try:
                rows = conn.execute("SELECT trait_name FROM tabular_organ_measurements;").fetchall()
                t_names = {r[0] for r in rows}
                self.assertIn("bench_sorus_length_mm", t_names)
                self.assertIn("gpa_centroid_size_mm", t_names)
            finally:
                conn.close()

    def test_dynamic_four_gate_trait_audit_works_for_any_genus_and_custom_traits(self) -> None:
        rng = np.random.default_rng(7)
        rows = []
        for sp_idx, sp in enumerate(("Quercus alba", "Quercus rubra", "Quercus virginiana")):
            for v_i in range(8):
                cat = f"Q{sp_idx}_{v_i}"
                ppm = 10.0 + 0.5 * (v_i % 4)
                base_cup = 12.0 + 4.5 * sp_idx + rng.normal(0, 0.35)
                for _rep in range(2):
                    rows.append({
                        "catalogNumber": cat,
                        "species_standardized": sp,
                        "pixels_per_mm": ppm,
                        "custom_cupule_width_mm": base_cup + rng.normal(0, 0.12),
                        "custom_dpi_artifact": 0.9 * ppm + rng.normal(0, 0.05),
                    })
        df = pd.DataFrame(rows)
        res = audit_dynamic_study_traits(df)
        self.assertEqual(res["n_traits_audited"], 2)
        by_name = {r["trait_name"]: r for r in res["traits"]}
        self.assertTrue(by_name["custom_cupule_width_mm"]["passed_all_gates"])
        self.assertGreater(by_name["custom_cupule_width_mm"]["gate3_kw_eta2"], 0.60)
        self.assertFalse(by_name["custom_dpi_artifact"]["gate4_pass"])

    def test_lightbox_2d_landmarks_and_bench_traits_curatorial_persistence(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            db_p = root / "study.sqlite"
            get_db_connection(db_p, init_schema=True).close()

            lm_res = record_curatorial_action_safe(
                db_p,
                catalog_number="CAREX009",
                action_type="SAVE_2D_LANDMARKS",
                curator_name="Brandon Fuller",
                curator_orcid="0000-0002-1234-5678",
                new_value={
                    "pixels_per_mm": 12.5,
                    "landmarks": [
                        {"index": 1, "name": "Callus Base", "x": 100, "y": 250},
                        {"index": 2, "name": "Beak Tip", "x": 102, "y": 40},
                    ],
                },
                rationale="Placed homologous Carex perigynium landmarks",
            )
            self.assertEqual(lm_res["mutated_rows"], 4)
            tps_out = root / "exports" / "landmarks_CAREX009.tps"
            self.assertTrue(tps_out.is_file())
            self.assertEqual(parse_tps_landmarks_file(tps_out)[0]["n_landmarks"], 2)

            bt_res = record_curatorial_action_safe(
                db_p,
                catalog_number="CAREX009",
                action_type="SAVE_BENCH_TRAITS",
                curator_name="Brandon Fuller",
                new_value={
                    "traits": [
                        {"name": "Perigynium Beak Length", "value": "1.85", "unit": "mm", "organ": "perigynium"},
                        {"name": "Perigynium Margin", "value": "winged_serrulate", "unit": "state", "state_label": "winged_serrulate", "state_index": 2},
                    ],
                },
                rationale="Ocular micrometer + dissecting scope bench traits",
            )
            self.assertEqual(bt_res["mutated_rows"], 2)


if __name__ == "__main__":
    unittest.main()
