"""Clade-specific cohort commentary and standalone per-workspace Screen Tour assembly.

Binds biological specimen callouts for all 3 real-voucher Sandbox cohorts
(`packera_flatrock`, `quercus_syngameon`, `asplenium_polyploid`) onto the 54-step
master curriculum, and builds Live-Study on-demand Screen Tours for all 10 workspaces.
"""

from __future__ import annotations

from copy import deepcopy
from typing import Any, Dict, List

from plantmatics.gui_backend.tutorial_curriculum_early import _step, build_early_curriculum_steps
from plantmatics.gui_backend.tutorial_curriculum_late import build_late_curriculum_steps

COHORT_CHAPTER_DEFAULTS: Dict[str, Dict[str, str]] = {
    "packera_flatrock": {
        "chrome": "This Packera Granite Flatrock sandbox isolates 18 genuine NCU/NY/WIS/MICH/BAYLU herbarium sheets in studies/_sandbox_packera_flatrock/ so you can explore real Appalachian Piedmont outcrop delimitation safely.",
        "harvester": "Watch for genuine cross-herbarium duplicates in this Packera cohort: Chapman #29 (duplicated at NCU & BAYLU) and Kowal #3197 (Holotype & Isotype of P. millefolium/flatrock vouchers).",
        "bench_prerun": "Inspect NCU00377925 (collected on Forty Acre Rock, SC, labeled Packera tomentosa) alongside the Kowal #3197 Type anchor—notice zero spoofed polygons exist prior to running Step 02.",
        "morphometrics": "Packera uses the herb_rosette_cauline bauplan so basal rosette blades stay strictly isolated from dissected upper cauline stem leaves during EFA and 32x360 ECT extraction.",
        "ecology": "11 real clipped WorldClim v2.1 bioclimatic and SOLUS 100 m soil-depth GeoTIFFs are pre-bound here to resolve granite flatrock shallow-soil microhabitats against mesic piedmont woodlands.",
        "genomics": "Authentic NCBI GenBank ITS/ETS alignments, an empirical SNP VCF, and CCDB chromosome counts (base x = 23, diploid 2n = 46) are staged in this Packera study.",
        "pipeline": "Running Steps 02-07 with herb_rosette_cauline and bifurcating_sexual_msc active segments all 18 real Packera sheets live and computes empirical morphospace, SDM rasters, and 300-DPI plates.",
        "bench_postrun": "After the live run, filter by MisID to inspect NCU00377925 on Forty Acre Rock: compare its real ONNX basal leaf polygons, dynamically cropped capitula, and 5-stream concordance pills.",
        "triage_maps": "Brush across granite-outcrop coordinates in South Carolina and North Carolina on the MapLibre canvas to watch P. millefolium and P. tomentosa segregate across empirical MFA PC1/PC2.",
        "sidecar": "Test real pixel cross-validation on Step 02 Packera leaf and capitulum crops, then run the Label-Permutation Negative Control to confirm the 4-Gate Firewall rejects shuffled noise.",
        "publication": "Compile an FSUS or FNA dichotomous key distinguishing granite flatrock Packera from sister lineages, verify ICN (!) marks on curated vouchers, and inspect IUCN redaction on narrow outcrop endemics.",
    },
    "quercus_syngameon": {
        "chrome": "This Quercus Woody Syngameon sandbox isolates genuine museum white-oak sheets (Q. alba, Q. stellata, Q. margaretta) in studies/_sandbox_quercus_syngameon/.",
        "harvester": "Look for authentic duplicate oak collections (TEX00218507 & TEX00218509) and digitized Type sheets merged across GBIF, SERNEC, and iDigBio.",
        "bench_prerun": "Compare lobed cut-branch oak vouchers against digitized Type specimens in 50/50 split view and test 2-click caliper calibration on a mounted centimeter scale bar.",
        "morphometrics": "Quercus activates the woody_simple_branch bauplan—allowing cut-branch herbarium sheets without requiring a basal rosette while quantifying oak lobe depth ratios via closed EFA + ECT.",
        "ecology": "Clipped WorldClim and deep-profile SOLUS soil GeoTIFFs (0-200 cm woody root zone) separate deep sandy Sandhills Q. margaretta from mesic upland Q. alba and Q. stellata.",
        "genomics": "Authentic NCBI GenBank Quercus ITS/cpDNA alignments, SNP markers, and diploid 2n = 24 CCDB cytology records are auto-synced to test gene flow across the white-oak syngameon.",
        "pipeline": "Running Steps 02-07 with woody_simple_branch and homoploid_syngameon active fits empirical morpho-edaphic boundaries while tolerating localized oak introgression.",
        "bench_postrun": "Inspect real LeafMachine3 polygons tracing deeply sinuate oak leaf lobes, verify caliper-scaled blade lengths, and audit 5-stream syngameon concordance pills.",
        "triage_maps": "Cross-filter Sandhills vs. Appalachian mesic oak localities on MapLibre to inspect how leaf lobing and deep soil sand content track taxon ellipses.",
        "sidecar": "Audit real Step 02 oak blade/cupule crops on actual image pixels and explore the 4-Gate verified Quercus Fagaceae Cupule & Trichome pack in the Community Hub.",
        "publication": "Compile an FNA or PhytoKeys white-oak treatment with empirical lobe-depth couplets, verified Specimens Examined (!), and a SHA-256 checked .plantmatics RO-Crate.",
    },
    "asplenium_polyploid": {
        "chrome": "This Asplenium Allopolyploid Fern sandbox isolates real Appalachian fern sheets (diploid A. platyneuron, diploid A. rhizophyllum, and fertile allotetraploid nothospecies Asplenium x ebenoides).",
        "harvester": "Verify how real diploid parental vouchers and Type specimens of the classic Wagner Appalachian Asplenium reticulate complex fuse cleanly across museum portals.",
        "bench_prerun": "Inspect entire undivided walking-fern fronds (A. rhizophyllum) alongside pinnate A. platyneuron and intermediate A. x ebenoides sheets in 50/50 Type split mode.",
        "morphometrics": "Asplenium engages the lycophyte_monilophyte_frond bauplan, routing pinna/frond dissection, rachis profiles, and sori crops without angiosperm rosette assumptions.",
        "ecology": "Real clipped WorldClim and calcareous-substrate SOLUS GeoTIFF layers capture the shaded limestone cliff microhabitats where both diploid parents meet and hybridize.",
        "genomics": "Authentic NCBI rbcL/trnL plastid alignments, empirical polymorphic SNP VCFs, and Wagner/CCDB chromosome counts (diploid 2n = 72 vs. allotetraploid 2n = 144) drive reticulate subgenome inference.",
        "pipeline": "Running Steps 02-07 with lycophyte_monilophyte_frond and allopolyploid_subgenome_reticulation active computes real frond polygons, calcareous niche models, and polyploid synthesis plates.",
        "bench_postrun": "Compare real segmented pinnae/fronds and dynamically cropped sori details between diploid parents and allotetraploid Asplenium x ebenoides, plus 5-stream ploidy/DNA pills.",
        "triage_maps": "Observe how allotetraploid Asplenium x ebenoides bridges its two diploid parents in empirical MFA morphospace while clustering on Appalachian calcareous outcrops on MapLibre.",
        "sidecar": "Evaluate real Step 02 fern frond/sori organ crops under the 4-Gate Firewall and verify rejection when labels are shuffled via the Permuted Null Control.",
        "publication": "Generate an ICN-compliant nothospecies treatment featuring flush multiplication signs (Asplenium ×ebenoides), exclamation marks (!) on examined sheets, and a verified RO-Crate.",
    },
}

COHORT_STEP_OVERRIDES: Dict[str, Dict[str, str]] = {
    "packera_flatrock": {
        "harvest_dedup_queue": "Spot Chapman #29 (merged across NCU & BAYLU) and Kowal #3197 (Holotype + Isotype exsiccatae group) right inside the fused Packera queue.",
        "bench_evidence_pills": "Select NCU00377925 (Forty Acre Rock, SC) to see how morphological leaf outlines and granite-outcrop edaphic layers flag its museum Packera tomentosa label for review.",
        "pub_specimens_methods_iucn": "Notice how narrow granite-flatrock endemics trigger automatic 0.1° coordinate fuzzing and AES-256-GCM vault protection in the IUCN Criterion B table.",
    },
    "quercus_syngameon": {
        "harvest_dedup_queue": "Check the TEX00218507 / TEX00218509 duplicate white-oak collections and see how cross-portal metadata fuses without duplicating statistical weight.",
        "triage_novel_synthesis": "With homoploid_syngameon active, Plantmatics distinguishes stable oak species maintained by edaphic selection from occasional F1 hybrids without over-splitting.",
    },
    "asplenium_polyploid": {
        "geno_intake_sync": "Verify the diploid (2n = 72, base x = 36) vs. allotetraploid (2n = 144) CCDB cytology table staged alongside real NCBI rbcL/trnL plastid alignments.",
        "triage_novel_synthesis": "With allopolyploid_subgenome_reticulation active, fertile tetraploid A. x ebenoides is recognized as a reproductively isolated hybridogenous lineage rather than dismissed as sterile noise.",
    },
}


def assemble_tutorial_curriculum(tutorial_id: str) -> Dict[str, Any]:
    """Build the complete 11-chapter, 54-step interactive curriculum for a Sandbox cohort."""
    tid = str(tutorial_id or "").strip().lower()
    raw_steps = [*build_early_curriculum_steps(), *build_late_curriculum_steps()]
    ch_defaults = COHORT_CHAPTER_DEFAULTS.get(tid, {})
    step_ov = COHORT_STEP_OVERRIDES.get(tid, {})

    steps: List[Dict[str, Any]] = []
    chapters_map: Dict[str, Dict[str, Any]] = {}
    for idx, spec in enumerate(raw_steps, start=1):
        item = deepcopy(spec)
        item["step"] = idx
        item["cohort_note"] = step_ov.get(item["step_id"]) or ch_defaults.get(item["chapter_id"], "")
        steps.append(item)

        cid = item["chapter_id"]
        if cid not in chapters_map:
            chapters_map[cid] = {
                "chapter_id": cid,
                "chapter_num": item["chapter_num"],
                "chapter_title": item["chapter_title"],
                "workspace": item["workspace"],
                "start_step_index": idx - 1,
                "step_count": 0,
                "requires_run_complete_after": False,
            }
        chapters_map[cid]["step_count"] += 1
        if item.get("requires_run_complete"):
            chapters_map[cid]["requires_run_complete_after"] = True

    return {
        "coach_marks": steps,
        "chapters": list(chapters_map.values()),
    }


def _welcome_hub_tour_steps() -> List[Dict[str, Any]]:
    title = "Home Hub: Studies, Tutorials & Goal Workflows"
    return [
        _step(
            "home_primary_actions", "home", 1, title, 1, "home_hub", "welcome_hub",
            "welcome-new-study-btn", ["welcome-install-wizard-btn", "welcome-settings-btn"],
            "Create a Study, Model Installer & Studio Settings",
            "The Home hero bar launches new isolated monograph studies, installs local LeafMachine3 ONNX vision models, manages downloads, and opens Settings.",
            [
                {"label": "New Study", "detail": "Launches the 3-step Study Wizard (taxon/geographic scope, bauplan, online/local/hybrid intake, or BYO spreadsheet import)."},
                {"label": "Model Installer", "detail": "Downloads SHA-256 verified LeafMachine3 ONNX models and optional regional data packs (with built-in GPU detection)."},
                {"label": "Downloads & Settings", "detail": "Inspect active background downloads or configure themes, ORCID profile, API vault, and compute threads."},
            ],
            "Every study created here gets its own isolated SQLite database, inputs folder, exports folder, and .pmproj project snapshot.",
        ),
        _step(
            "home_recent_studies", "home", 1, title, 2, "home_hub", "welcome_hub",
            "recent-studies-section", ["welcome-import-pmproj-btn", "welcome-import-rocrate-btn"],
            "Recent Studies, Open .pmproj Image & Open .plantmatics Archive",
            "Lists all Live Studies belonging to the signed-in researcher with instant one-click reopen, rename, duplicate, export, or archival import.",
            [
                {"label": "Open .pmproj Project", "detail": "Imports a portable Plantmatics project image with every setting, lab session, and SQLite table restored intact."},
                {"label": "Import .plantmatics RO-Crate", "detail": "Loads a published peer-review archive into Reviewer Reader mode with automatic SHA-256 verification."},
                {"label": "Study Cards", "detail": "Switch between active research projects at will without reconfiguring bauplans, palettes, or analysis selections."},
            ],
            "Researcher-scoped project lists keep multiple investigators' ongoing monographs cleanly separated on shared herbarium computers.",
        ),
        _step(
            "home_tutorials_workflows", "home", 1, title, 3, "home_hub", "welcome_hub",
            "tutorial-card-packera_flatrock", ["welcome-recipe-full_monograph", "welcome-heading"],
            "Offline Real-Data Tutorials & Goal-Driven Workflows",
            "Launch any of the 3 real-voucher Sandbox Mini-Runs (Packera, Quercus, Asplenium) or jump straight into a pre-configured goal-driven workflow.",
            [
                {"label": "Tutorial Cards", "detail": "Open a complete 11-chapter, 54-component guided mini-run on genuine museum scans with zero pre-baked results."},
                {"label": "Workflow Recipes", "detail": "Pre-wire the Pipeline stages for Full Monographs, Rapid MisID Triage, Morpho-Ecological Delimitation, or Phylogenomics."},
            ],
            "Practicing on real digitized herbarium sheets across three distinct plant bauplans builds confidence before running large museum loans.",
        ),
    ]


def build_workspace_screen_tours() -> Dict[str, List[Dict[str, Any]]]:
    """Build standalone on-demand component tours for every workspace inside any Live Study."""
    all_steps = [*build_early_curriculum_steps(), *build_late_curriculum_steps()]
    by_ws: Dict[str, List[Dict[str, Any]]] = {"welcome_hub": _welcome_hub_tour_steps()}

    for spec in all_steps:
        if spec["chapter_id"] == "chrome":
            continue
        ws = spec["workspace"]
        item = deepcopy(spec)
        item["cohort_note"] = ""
        item["requires_run_complete"] = False
        by_ws.setdefault(ws, []).append(item)

    # Number each workspace's standalone tour sequentially (1..K)
    for ws, items in by_ws.items():
        for idx, it in enumerate(items, start=1):
            it["step"] = idx
            it["chapter_num"] = 1
            if ws == "specimen_bench_3col":
                it["chapter_title"] = "Specimen Bench Complete Tour"
    return by_ws
