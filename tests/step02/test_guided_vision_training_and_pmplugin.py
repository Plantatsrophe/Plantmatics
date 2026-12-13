"""Phase C tests: Guided 5-Step Vision Model Training Studio, anti-leakage CV, Tier 1/2, & .pmplugin roundtrip."""

from __future__ import annotations

import json
from pathlib import Path
import tempfile
import unittest

from fastapi.testclient import TestClient

from plantmatics.gui_backend.app import create_plantmatics_app
from plantmatics.gui_backend.sidecar_plugin_service import inspect_pmplugin_bundle
from plantmatics.vision.training.vision_training_engine import (
    build_grouped_cv_splits,
    rank_active_learning_queue,
    train_tier1_sidecar_model,
)
from plantmatics.vision.training.vision_training_templates import (
    build_custom_trait_schema_spec,
    list_vision_training_templates,
)


class TestGuidedVisionTrainingAndPmplugin(unittest.TestCase):
    def test_custom_trait_schemas_across_all_5_templates_and_anti_leakage_splits(self) -> None:
        tpl_info = list_vision_training_templates("lycophyte_monilophyte_frond")
        self.assertEqual(len(tpl_info["templates"]), 5)
        self.assertGreaterEqual(len(tpl_info["bauplan_starter_presets"]), 2)
        self.assertEqual(len(tpl_info["tutorial_steps"]), 5)

        specs = [
            build_custom_trait_schema_spec(
                template_id="organ_detection_mask", trait_name="Sorus Patch Count",
                organ_target="fertile_pinna", bauplan_id="lycophyte_monilophyte_frond",
                class_labels=["sorus", "sterile_pinna"],
            ),
            build_custom_trait_schema_spec(
                template_id="discrete_classifier", trait_name="Indusium Shape",
                organ_target="sorus", bauplan_id="lycophyte_monilophyte_frond",
                class_labels=["reniform", "peltate", "linear", "absent"],
            ),
            build_custom_trait_schema_spec(
                template_id="coral_ordinal", trait_name="Cupule Trichome Density",
                organ_target="fruit_cupule", bauplan_id="woody_simple_branch",
                ordinal_anchors=[
                    {"level": 0, "label": "Glabrous", "description": "Bare"},
                    {"level": 1, "label": "Sparse", "description": "Few stellate hairs"},
                    {"level": 2, "label": "Velutinous", "description": "Dense wool"},
                ],
            ),
            build_custom_trait_schema_spec(
                template_id="continuous_regressor", trait_name="Perigynium Beak Length",
                organ_target="perigynium", bauplan_id="graminoid_cyperoid_culm", unit="mm",
            ),
            build_custom_trait_schema_spec(
                template_id="keypoint_landmarker", trait_name="Labellum Landmarks",
                organ_target="labellum", bauplan_id="petaloid_geophyte_monocot",
                landmark_names=["Base", "Left Lobe", "Right Lobe", "Apex", "Spur Tip"],
            ),
        ]
        self.assertEqual(specs[1]["column_slug"], "custom_indusium_shape")
        self.assertEqual(specs[1]["downstream_propagation"]["phase_d_key_trait_type"], "discrete")
        self.assertEqual(specs[3]["downstream_propagation"]["phase_d_key_label"], "Perigynium Beak Length (mm)")

        # Verify duplicate exsiccatae sheets NEVER split across train & val
        anns = [
            {"catalogNumber": "NCU001", "recordedBy": "Radford", "recordNumber": "4120", "institutionCode": "NCU", "species": "Quercus alba", "value": 1},
            {"catalogNumber": "NY001", "recordedBy": "Radford", "recordNumber": "4120", "institutionCode": "NY", "species": "Quercus alba", "value": 1},
            {"catalogNumber": "DUKE002", "recordedBy": "Weakley", "recordNumber": "880", "institutionCode": "DUKE", "species": "Quercus rubra", "value": 2},
            {"catalogNumber": "NCU003", "recordedBy": "Sorrie", "recordNumber": "550", "institutionCode": "NCU", "species": "Quercus rubra", "value": 2},
            {"catalogNumber": "MEL004", "recordedBy": "Mueller", "recordNumber": "101", "institutionCode": "MEL", "species": "Quercus alba", "value": 0},
            {"catalogNumber": "K005", "recordedBy": "Hooker", "recordNumber": "77", "institutionCode": "K", "species": "Quercus alba", "value": 0},
        ]
        folds = build_grouped_cv_splits(anns, n_splits=3, leave_one_herbarium_out=False)
        for fld in folds:
            # Indices 0 and 1 share Radford #4120 and must never be split
            self.assertEqual(0 in fld["val_idx"], 1 in fld["val_idx"])

        loho_folds = build_grouped_cv_splits(anns, leave_one_herbarium_out=True)
        self.assertGreaterEqual(len(loho_folds), 4)
        for fld in loho_folds:
            held_inst = fld["held_out_herbarium"]
            tr_insts = {anns[i]["institutionCode"] for i in fld["train_idx"]}
            self.assertNotIn(held_inst, tr_insts)

    def test_active_learning_prioritizes_unseen_taxon_and_herbarium(self) -> None:
        schema = build_custom_trait_schema_spec(
            template_id="discrete_classifier", trait_name="Indusium Shape",
            organ_target="sorus", class_labels=["reniform", "peltate"],
        )
        labeled = [
            {"catalogNumber": "NCU1", "species": "Asplenium trichomanes", "institutionCode": "NCU", "label": "reniform"},
            {"catalogNumber": "NCU2", "species": "Asplenium trichomanes", "institutionCode": "NCU", "label": "reniform"},
        ]
        candidates = [
            {"catalogNumber": "NCU3", "species_standardized": "Asplenium trichomanes", "institutionCode": "NCU"},
            {"catalogNumber": "K99", "species_standardized": "Asplenium ruta-muraria", "institutionCode": "K"},
        ]
        queue = rank_active_learning_queue(candidates, labeled, schema)
        self.assertEqual(queue[0]["catalogNumber"], "K99")
        self.assertIn("Unseen taxon", queue[0]["reason"])
        self.assertIn("New herbarium scanner", queue[0]["reason"])

    def test_end_to_end_vision_training_api_tier1_tier2_onnx_and_pmplugin_roundtrip(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            app = create_plantmatics_app(workspace_root=root, db_path=root / "data" / "plantmatics.sqlite")
            client = TestClient(app)

            r_tpl = client.get("/api/v2/vision-training/templates?bauplan_id=woody_simple_branch")
            self.assertEqual(r_tpl.status_code, 200)
            self.assertEqual(len(r_tpl.json()["templates"]), 5)

            # Create custom CORAL ordinal training session with user-defined trait name
            r_sess = client.post("/api/v2/vision-training/sessions", json={
                "template_id": "coral_ordinal",
                "trait_name": "Abaxial Stellate Wool Score",
                "organ_target": "sun_leaf_abaxial",
                "bauplan_id": "woody_simple_branch",
                "ordinal_anchors": [
                    {"level": 0, "label": "Glabrous", "description": "No hairs"},
                    {"level": 1, "label": "Axillary", "description": "Vein axils only"},
                    {"level": 2, "label": "Scattered", "description": "Sparse blade hairs"},
                    {"level": 3, "label": "Velutinous", "description": "Continuous wool"},
                ],
                "candidate_vouchers": [
                    {"catalogNumber": "NCU901", "species_standardized": "Quercus alba", "institutionCode": "NCU", "pixels_per_mm": 11.8},
                ],
            })
            self.assertEqual(r_sess.status_code, 200)
            sid = r_sess.json()["session_id"]
            self.assertEqual(r_sess.json()["trait_schema"]["column_slug"], "custom_abaxial_stellate_wool_score")

            # Seed curated multi-herbarium batch & add one hard-negative annotation
            r_seed = client.post(f"/api/v2/vision-training/sessions/{sid}/seed-starter")
            self.assertEqual(r_seed.status_code, 200)
            self.assertEqual(r_seed.json()["label_balance"]["n_total"], 16)

            r_ann = client.post(f"/api/v2/vision-training/sessions/{sid}/annotations", json={
                "catalogNumber": "NCU901", "species": "Archival_Background", "institutionCode": "NCU",
                "is_hard_negative": True, "hard_negative_kind": "barcode", "label": "hard_negative:barcode", "value": -1,
            })
            self.assertEqual(r_ann.status_code, 200)
            self.assertEqual(r_ann.json()["label_balance"]["n_hard_negatives"], 1)

            # Tier 1 CPU training + real held-out 4-Gate Firewall + Visual Error Inspector
            r_train = client.post(f"/api/v2/vision-training/sessions/{sid}/train", json={
                "leave_one_herbarium_out": True,
                "author_name": "Brandon Fuller",
                "author_orcid": "0000-0002-1234-5678",
            })
            self.assertEqual(r_train.status_code, 200)
            tr_res = r_train.json()["training_result"]
            self.assertEqual(tr_res["split_strategy"], "leave_one_herbarium_out")
            self.assertTrue(tr_res["scorecard"]["passed_all_gates"], tr_res["scorecard"])
            self.assertGreaterEqual(len(tr_res["worst_errors"]), 4)
            self.assertTrue(tr_res["botanical_model_card"]["anti_leakage_verified"])

            # Tier 2 YOLO/COCO + GPU/SLURM export
            r_t2 = client.post(f"/api/v2/vision-training/sessions/{sid}/export-tier2", json={"include_slurm_script": True})
            self.assertEqual(r_t2.status_code, 200)
            t2 = r_t2.json()
            self.assertTrue(Path(t2["data_yaml_path"]).is_file())
            self.assertTrue(Path(t2["coco_annotations_path"]).is_file())
            self.assertTrue(Path(t2["slurm_script_path"]).is_file())

            # External .onnx drop-in import
            dummy_onnx = root / "external_stellate.onnx"
            dummy_onnx.write_bytes(b"ONNX_SYNTHETIC_WEIGHTS_HEADER_V2_0123456789")
            r_onnx = client.post(f"/api/v2/vision-training/sessions/{sid}/import-onnx", json={"onnx_path": str(dummy_onnx)})
            self.assertEqual(r_onnx.status_code, 200)
            self.assertTrue(r_onnx.json()["verified_non_empty"])

            # Package signed .pmplugin with embedded Botanical Model Card + activate in Study
            study_dir = root / "my_oak_study"
            r_pkg = client.post(f"/api/v2/vision-training/sessions/{sid}/package-and-activate", json={
                "author_name": "Brandon Fuller",
                "author_orcid": "0000-0002-1234-5678",
                "study_dir": str(study_dir),
            })
            self.assertEqual(r_pkg.status_code, 200)
            pkg = r_pkg.json()
            inspected = inspect_pmplugin_bundle(pkg["plugin_path"])
            self.assertTrue(inspected["valid"])
            self.assertEqual(inspected["botanical_model_card"]["column_slug"], "custom_abaxial_stellate_wool_score")
            self.assertEqual(inspected["custom_trait_schema"]["trait_name"], "Abaxial Stellate Wool Score")

            reg_path = Path(pkg["study_registration"]["registry_path"])
            self.assertTrue(reg_path.is_file())
            reg_data = json.loads(reg_path.read_text(encoding="utf-8"))
            self.assertEqual(reg_data["sidecars"][0]["column_slug"], "custom_abaxial_stellate_wool_score")


if __name__ == "__main__":
    unittest.main()
