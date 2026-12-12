#!/usr/bin/env python3
"""
Centralized static AST and regex hygiene suite verifying archive isolation,
zero retired segmentation/helper tokens, strict per-module line ceilings,
pure POSIX ERE in R, multithreading pool hygiene, and test-suite guardrails.
"""

from __future__ import annotations

import ast
import re
import sys
import unittest
from pathlib import Path
from typing import Dict, List, Tuple

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from tests._fixtures import _hygiene_specs
from tests._fixtures._hygiene_specs import (
    ARCHIVE_MARKER,
    EXCLUDED_DIRS,
    EXTRA_500_LINE_BOUNDED_MODULES,
    FORBIDDEN_OBSOLETE_SAM2_AND_PRUNED_HELPER_TOKENS,
    RAW_STRICT_LINE_CEILINGS,
)

SELF_PATH = Path(__file__).resolve()
HYGIENE_SPECS_PATH = Path(_hygiene_specs.__file__).resolve()
_LEGACY_WORKSTATION_PATH = "/" + "home/brandon/" + "Packera_dubia_morphometrics"


def iter_active_source_files(include_shell: bool = False) -> List[Path]:
    """Return active .py, .R (and optionally .sh) files under plantmatics/, tests/, tools/, and root."""
    exts = ("*.py", "*.R", "*.sh") if include_shell else ("*.py", "*.R")
    files: List[Path] = []
    for ext in exts:
        for root_file in sorted(PROJECT_ROOT.glob(ext)):
            resolved = root_file.resolve()
            if resolved.is_file():
                files.append(resolved)
    for sub in ("plantmatics", "tests", "tools"):
        sub_dir = PROJECT_ROOT / sub
        if not sub_dir.is_dir():
            continue
        for ext in exts:
            for path in sorted(sub_dir.rglob(ext)):
                resolved = path.resolve()
                if not resolved.is_file():
                    continue
                if set(resolved.relative_to(PROJECT_ROOT).parts) & EXCLUDED_DIRS:
                    continue
                files.append(resolved)
    return files


_BOUNDARY_FORBIDDEN_TOKENS = ("x_norm", "y_norm", "ingest_genetic_data")
_SIMPLE_FORBIDDEN_TOKENS: Tuple[str, ...] = tuple(
    t for t in FORBIDDEN_OBSOLETE_SAM2_AND_PRUNED_HELPER_TOKENS
    if t not in (*_BOUNDARY_FORBIDDEN_TOKENS, "fig06c_")
) + (_LEGACY_WORKSTATION_PATH,)
_SPECIAL_FORBIDDEN_RE = re.compile(
    "|".join(
        [rf"(?<![A-Za-z0-9_]){re.escape(t)}(?![A-Za-z0-9_])" for t in _BOUNDARY_FORBIDDEN_TOKENS]
        + [r"fig06c_(?!cytonuclear_paralog_cytotype)"]
    )
)
_SPECIAL_GUARD_SUBSTRS = (*_BOUNDARY_FORBIDDEN_TOKENS, "fig06c_")


class TestCodeHygiene(unittest.TestCase):
    """Cached AST and regex hygiene checks across active source and test modules."""

    _all_files: List[Path] = []
    _texts: Dict[Path, str] = {}
    _lines: Dict[Path, List[str]] = {}
    _py_asts: Dict[Path, ast.AST] = {}

    @classmethod
    def setUpClass(cls) -> None:
        cls._all_files = iter_active_source_files(include_shell=True)
        cls._texts = {p: p.read_text(encoding="utf-8", errors="ignore") for p in cls._all_files}
        cls._lines = {p: txt.splitlines() for p, txt in cls._texts.items()}
        cls._py_asts = {p: ast.parse(cls._texts[p], filename=str(p)) for p in cls._all_files if p.suffix == ".py"}

    def test_no_active_files_reference_legacy_folders_via_grep(self):
        """Scan all active .py, .R, and .sh files and fail if any references the archive folder."""
        violations: List[str] = []
        for src_path in self._all_files:
            if ARCHIVE_MARKER not in self._texts[src_path]:
                continue
            rel = src_path.relative_to(PROJECT_ROOT)
            for lineno, line in enumerate(self._lines[src_path], start=1):
                if ARCHIVE_MARKER in line:
                    violations.append(f"{rel}:{lineno}: {line.strip()}")
        self.assertEqual(violations, [], f"Active source files must not reference '{ARCHIVE_MARKER}':\n" + "\n".join(violations))

    def test_no_files_or_folders_named_lm2_or_leafmachine2(self):
        """Verify that zero files or folders in the workspace use 'lm2' or 'leafmachine2' in their naming."""
        import os

        skip_dirs = {".git", ".venv", ".venv_LM3", "LeafMachine3", "data", "runs", "outputs", "node_modules", "dist", "target", "playwright-report", "test-results"}
        bad_paths: List[str] = []
        for root, dirnames, filenames in os.walk(PROJECT_ROOT):
            dirnames[:] = sorted(d for d in dirnames if d not in skip_dirs)
            rel_root = Path(root).relative_to(PROJECT_ROOT)
            for name in (*dirnames, *filenames):
                name_low = name.lower()
                if "lm2" in name_low or "leafmachine2" in name_low:
                    bad_paths.append(str(rel_root / name))
        self.assertEqual(bad_paths, [], "No files or folders may use 'lm2' or 'leafmachine2':\n" + "\n".join(bad_paths))

    def test_no_active_files_reference_obsolete_sam2_lm2_or_pruned_helpers(self):
        """Fast C-substring + boundary-regex scan for retired tokens and hardcoded workstation paths."""
        violations: List[str] = []
        skip_paths = {SELF_PATH, HYGIENE_SPECS_PATH, (HYGIENE_SPECS_PATH.parent / "_hygiene_tokens.py").resolve()}
        for src_path in self._all_files:
            if src_path in skip_paths:
                continue
            txt = self._texts[src_path]
            hit_simple = [t for t in _SIMPLE_FORBIDDEN_TOKENS if t in txt]
            check_special = any(s in txt for s in _SPECIAL_GUARD_SUBSTRS)
            if not hit_simple and not check_special:
                continue
            rel = src_path.relative_to(PROJECT_ROOT)
            for lineno, line in enumerate(self._lines[src_path], start=1):
                for tok in hit_simple:
                    if tok in line:
                        violations.append(f"{rel}:{lineno} [{tok}]: {line.strip()}")
                if check_special:
                    m = _SPECIAL_FORBIDDEN_RE.search(line)
                    if m:
                        violations.append(f"{rel}:{lineno} [{m.group(0)}]: {line.strip()}")
        self.assertEqual(violations, [], "Active source files contain forbidden retired tokens:\n" + "\n".join(violations))

    def test_new_public_genomics_modules_respect_500_line_ceiling(self):
        """Enforce universal <500-line ceiling on 100% of active .py/.R/.sh files plus stricter registered ceilings."""
        strict_ceilings = { (PROJECT_ROOT / rel).resolve(): lim for rel, lim in RAW_STRICT_LINE_CEILINGS }
        bounded_paths = (*strict_ceilings.keys(), *((PROJECT_ROOT / rel).resolve() for rel in EXTRA_500_LINE_BOUNDED_MODULES))
        for mod_path in bounded_paths:
            self.assertTrue(mod_path.exists(), f"Missing expected bounded module: {mod_path}")
            line_count = len(self._lines.get(mod_path) or mod_path.read_text(encoding="utf-8").splitlines())
            self.assertLess(line_count, 500, f"{mod_path.relative_to(PROJECT_ROOT)} exceeds 500-line ceiling ({line_count} lines)")
            if mod_path in strict_ceilings:
                ceiling = strict_ceilings[mod_path]
                self.assertLess(line_count, ceiling, f"{mod_path.relative_to(PROJECT_ROOT)} exceeds {ceiling}-line ceiling ({line_count} lines)")
        oversized = [
            f"{p.relative_to(PROJECT_ROOT)} ({len(self._lines[p])} lines)"
            for p in self._all_files
            if len(self._lines[p]) >= 500
        ]
        self.assertEqual(oversized, [], "Universal <500-line ceiling violated by active source files:\n" + "\n".join(oversized))

    def test_step01_and_step06_split_posix_and_mmrr_hygiene(self):
        """Assert legacy monoliths stay deleted, 100% of active R files use pure POSIX ERE, and zero abs(lat) IBE forgery."""
        retired_monoliths = (
            "test_voucher_harvester.py", "test_segment_and_extract.py", "test_fourier_extractor.py",
            "test_gmm_morphotools.py", "test_genomic_integration.py", "test_triage_dashboard_synthesis.py",
            "test_main_pipeline_cli.py", "test_sql_pipeline_handshake.py", "test_p0_monograph_regressions.py",
            "test_p1_linkage_and_overrides.py", "test_p5_gdi_and_mst_disjunction.py",
            "test_morphometrics_tier1_tier2_upgrades.py", "test_configure_leafmachine3.py",
            "test_geometry_edge_cases.py", "test_step02_petiole_and_geodesic_height.py",
            "test_capitulum_phenology.py", "test_floral_model_b_and_phyllary.py",
            "test_packera_lm3_annotation_pipeline.py",
        )
        for fname in retired_monoliths:
            self.assertFalse((PROJECT_ROOT / "scripts" / "tests" / fname).exists(), f"Legacy monolith must remain deleted: {fname}")
        perl_re = re.compile(r"\\\\[sdwb]|\(\?:")
        active_r_files = [p for p in self._all_files if p.suffix == ".R"]
        self.assertTrue(active_r_files, "Expected active R source files to audit")
        perl_hits: List[str] = []
        for r_path in active_r_files:
            if not perl_re.search(self._texts[r_path]):
                continue
            rel = r_path.relative_to(PROJECT_ROOT)
            for lineno, line in enumerate(self._lines[r_path], start=1):
                if not line.lstrip().startswith("#") and perl_re.search(line):
                    perl_hits.append(f"{rel}:{lineno}: {line.strip()}")
        self.assertEqual(perl_hits, [], "All active R files must use pure POSIX ERE instead of Perl escapes:\n" + "\n".join(perl_hits))
        mmrr_p = (PROJECT_ROOT / "plantmatics" / "genomics" / "phylo" / "step06_spatial_landscape_genomics.R").resolve()
        self.assertNotIn("abs(lat", self._texts[mmrr_p], "step06_spatial_landscape_genomics.R must never substitute abs(lat into eco_mat")

    def test_data_flat_directories_symlinks_and_pdf_hygiene(self):
        """Verify flat data/cytology and data/taxonomy dirs, zero broken symlinks, and zero PDF figure artifacts."""
        cytology_dir = PROJECT_ROOT / "data" / "cytology"
        self.assertTrue(cytology_dir.is_dir(), f"Missing expected cytology directory: {cytology_dir}")
        self.assertEqual([p.name for p in cytology_dir.iterdir() if p.is_dir()], [])
        taxonomy_dir = PROJECT_ROOT / "data" / "taxonomy"
        if taxonomy_dir.exists():
            self.assertTrue(taxonomy_dir.is_dir())
            self.assertEqual([p.name for p in taxonomy_dir.iterdir() if p.is_dir()], [])
        broken: List[str] = []
        for root_dir in (PROJECT_ROOT / "models", PROJECT_ROOT / "plantmatics", PROJECT_ROOT / "tools"):
            if root_dir.exists():
                for entry in root_dir.rglob("*"):
                    if "__pycache__" not in entry.parts and entry.is_symlink() and not entry.exists():
                        broken.append(str(entry.relative_to(PROJECT_ROOT)))
        runs_dir = PROJECT_ROOT / "runs"
        if runs_dir.exists():
            for entry in runs_dir.glob("latest*"):
                if entry.is_symlink() and not entry.exists():
                    broken.append(str(entry.relative_to(PROJECT_ROOT)))
        self.assertEqual(broken, [], f"Broken symlinks detected: {broken}")
        found_pdfs: List[str] = []
        if (PROJECT_ROOT / "Rplots.pdf").exists() or (PROJECT_ROOT / "Rplots.pdf").is_symlink():
            found_pdfs.append("Rplots.pdf")
        out_figs = PROJECT_ROOT / "outputs" / "figures"
        if out_figs.exists():
            found_pdfs.extend(str(p.relative_to(PROJECT_ROOT)) for p in out_figs.rglob("*.pdf"))
        if runs_dir.exists():
            for fig_dir in runs_dir.glob("*/outputs/figures"):
                if not fig_dir.is_symlink():
                    found_pdfs.extend(str(p.relative_to(PROJECT_ROOT)) for p in fig_dir.rglob("*.pdf"))
        self.assertEqual(found_pdfs, [], f"Unexpected PDF figure artifacts found: {sorted(found_pdfs)}")

    def test_no_duplicate_python_defs_in_same_scope(self):
        """Assert zero shadowed or duplicate def/async def/class definitions within any module or class body."""
        def _is_overload(node: ast.AST) -> bool:
            return any(
                (isinstance(d, ast.Name) and d.id == "overload") or (isinstance(d, ast.Attribute) and d.attr == "overload")
                for d in getattr(node, "decorator_list", [])
            )

        def _check_body(body: List[ast.stmt], scope_label: str, dupes: List[str]) -> None:
            seen: Dict[str, int] = {}
            for stmt in body:
                if isinstance(stmt, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
                    if _is_overload(stmt):
                        continue
                    if stmt.name in seen:
                        dupes.append(f"{scope_label}:{stmt.lineno} duplicates {stmt.name} (first at L{seen[stmt.name]})")
                    else:
                        seen[stmt.name] = stmt.lineno
                    if isinstance(stmt, ast.ClassDef):
                        _check_body(stmt.body, f"{scope_label}.{stmt.name}", dupes)

        dupes: List[str] = []
        for py_path, tree in self._py_asts.items():
            if isinstance(tree, ast.Module):
                _check_body(tree.body, str(py_path.relative_to(PROJECT_ROOT)), dupes)
        self.assertEqual(dupes, [], "Duplicate Python definitions found in same scope:\n" + "\n".join(dupes))

    def test_multithreading_workspace_rule_and_pool_hygiene(self):
        """Verify multithreading workspace rule, with-managed executors, and plantmatics_par_lapply routing."""
        rule_p = PROJECT_ROOT / ".agents" / "rules" / "multithreading.md"
        agents_md = PROJECT_ROOT / "AGENTS.md"
        if rule_p.is_file() and agents_md.is_file():
            r_txt = rule_p.read_text(encoding="utf-8")
            self.assertIn("trigger: always_on", r_txt)
            self.assertTrue("\u2013" not in r_txt and "\u2014" not in r_txt)
            self.assertIn(".agents/rules/multithreading.md", agents_md.read_text(encoding="utf-8"))
        bad_r = [
            f"{p.relative_to(PROJECT_ROOT)}:{i}"
            for p in self._all_files
            if p.suffix == ".R" and p.name != "db_r_env_parallel.R"
            for i, ln in enumerate(self._lines[p], 1)
            if not ln.lstrip().startswith("#") and "parallel::mclapply(" in ln
        ]
        self.assertEqual(bad_r, [], f"Active .R files must route through plantmatics_par_lapply(): {bad_r}")
        bad_py: List[str] = []
        for p, tree in self._py_asts.items():
            if "tests" in p.relative_to(PROJECT_ROOT).parts or "PoolExecutor" not in self._texts[p]:
                continue
            wc = {id(it.context_expr) for n in ast.walk(tree) if isinstance(n, ast.With) for it in n.items}
            bad_py.extend(
                f"{p.relative_to(PROJECT_ROOT)}:{n.lineno}"
                for n in ast.walk(tree)
                if isinstance(n, ast.Call)
                and getattr(n.func, "id", getattr(n.func, "attr", "")) in {"ThreadPoolExecutor", "ProcessPoolExecutor"}
                and id(n) not in wc
            )
        self.assertEqual(bad_py, [], f"Executors must use a 'with' context manager: {bad_py}")

    def test_unit_test_suite_anti_regression_guardrails(self):
        """Ban bare cold Rscript calls, unguarded R tests in --fast, ungated live DB/CSV scans, and one-off wave names."""
        cold_r_re = re.compile(r"""subprocess\.(?:run|Popen|check_output|check_call)\s*\(\s*\[\s*['"]Rscript['"]""")
        r_call_re = re.compile(r"\b(?:run_warm_r_cmd|get_warm_r_session)\s*\(")
        fast_guard_re = re.compile(r"\b(?:rscript_available|PLANTMATICS_FAST_AUDIT)\b")
        live_db_re = re.compile(
            r"""PROJECT_ROOT\s*/\s*['"]data['"]\s*/\s*(?:['"]plantmatics\.sqlite['"]|['"]tables['"]\s*/\s*['"]curated_vouchers\.csv['"])"""
        )
        oneoff_re = re.compile(r"(?:_overhaul|_audit_hygiene|_vision_hygiene|_rereview|_oneoff|_tmp)[A-Za-z0-9_]*\.py$")
        bad_cold, bad_fast, bad_live, bad_names = [], [], [], []
        for p in self._all_files:
            rel = p.relative_to(PROJECT_ROOT)
            if rel.parts[0] != "tests" or not p.name.startswith("test_") or p == SELF_PATH:
                continue
            if oneoff_re.search(p.name):
                bad_names.append(str(rel))
            txt = self._texts[p]
            if cold_r_re.search(txt):
                bad_cold.append(str(rel))
            if r_call_re.search(txt) and not fast_guard_re.search(txt):
                bad_fast.append(str(rel))
            if live_db_re.search(txt) and "live_data_enabled" not in txt:
                bad_live.append(str(rel))
        self.assertEqual(bad_names, [], f"One-off/wave test filenames must be promoted and deleted: {bad_names}")
        self.assertEqual(bad_cold, [], f"Tests must route R via WarmRSession (no cold Rscript subprocess): {bad_cold}")
        self.assertEqual(bad_fast, [], f"Warm-R tests must guard against --fast: {bad_fast}")
        self.assertEqual(bad_live, [], f"Live plantmatics.sqlite / curated_vouchers.csv reads must gate on live_data_enabled(): {bad_live}")
        uth_rule = PROJECT_ROOT / ".agents" / "rules" / "unit-test-hygiene.md"
        agents_md = PROJECT_ROOT / "AGENTS.md"
        if uth_rule.is_file() and agents_md.is_file():
            uth_txt = uth_rule.read_text(encoding="utf-8")
            self.assertIn("trigger: always_on", uth_txt)
            self.assertTrue("\u2013" not in uth_txt and "\u2014" not in uth_txt)
            self.assertIn(".agents/rules/unit-test-hygiene.md", agents_md.read_text(encoding="utf-8"))

    def test_domain_statistical_and_figure_contract_guardrails(self):
        """Enforce centralized Steps 04 to 07 statistical, retired-token, dubia-hardcoding, and figure contract invariants."""
        lda_re = re.compile(r"\bMASS::lda\b|\blda\s*\(")
        r_str_re = re.compile(r'"([^"\\]|\\.)*"|\'([^\'\\]|\\.)*\'', re.DOTALL)
        bad_lda = [
            f"{p.relative_to(PROJECT_ROOT)}:{i}"
            for p in self._all_files
            if p.suffix == ".R" and p.relative_to(PROJECT_ROOT).parts[:2] == ("plantmatics", "morphometrics")
            for i, ln in enumerate(self._lines[p], 1)
            if not ln.lstrip().startswith("#") and lda_re.search(ln)
        ]
        self.assertEqual(bad_lda, [], f"Step 04 morphometrics must use shrinkage CDA instead of unregularized MASS::lda: {bad_lda}")
        self.assertNotIn("TukeyHSD", self._texts[(PROJECT_ROOT / "plantmatics/ecology/niche_and_sdm/step05_phenology_ecotypes.R").resolve()])
        self.assertNotIn("X_dapc[ref_idx[tr_sub]", self._texts[(PROJECT_ROOT / "plantmatics/genomics/phylo/06_genomic_phylogenomics.R").resolve()])

        for rel, toks in (
            ("plantmatics/genomics/ingest/06_ingest_genetic_data.py", ("KNOWN_NOVEL_OR_HYBRID_POPS", "POPULATION_ALIAS_MAP")),
            ("plantmatics/genomics/ingest/step06_sample_metadata_utils.py", ("KNOWN_NOVEL_OR_HYBRID_POPS", "POPULATION_ALIAS_MAP")),
            ("plantmatics/genomics/ingest/step06_synonym_utils.py", ("kf584255", "42947")),
            ("plantmatics/genomics/download/organellar_cytonuclear_utils.py", ("kf584255", "42947")),
            ("plantmatics/genomics/download/skim_offtarget_organellar.py", ("_IUPAC_PAIR", "get_organelle_from_reads.py")),
        ):
            txt = self._texts[(PROJECT_ROOT / rel).resolve()]
            for tok in toks:
                self.assertNotIn(tok, txt, f"{rel} contains forbidden Step 06 token: {tok}")

        s07_retired = ("chisq99_" + "type_morph", "non_" + "anth_cnt", "geno_sNMF_" + "entropy", "bisse_net_" + "div_rate")
        legacy_pol, legacy_q12 = "pol" + "aris_", "interclass_" + "het_Q12"
        for p in self._all_files:
            rel = p.relative_to(PROJECT_ROOT)
            if p.suffix != ".R" or not (
                rel.parts[:2] == ("plantmatics", "synthesis")
                or p.name == "genomic_triage_utils.R"
                or rel.parts[:2] == ("plantmatics", "figures") and p.name.startswith("step07")
            ):
                continue
            txt = self._texts[p]
            for tok in s07_retired:
                self.assertNotIn(tok, txt, f"Retired Step 07 token {tok} found in {rel}")
            if p.name != "step07_organellar_triage_utils.R":
                self.assertNotIn(legacy_q12, txt, f"Retired token {legacy_q12} found in {rel}")
            for m in r_str_re.finditer(txt):
                self.assertNotIn(legacy_pol, m.group(0)[1:-1], f"Legacy soil token {legacy_pol} in {rel}")
        for fig_rel in ("plantmatics/figures/synth_plates/step07_figures.R", "plantmatics/figures/synth_plates/step07b_network_figures.R"):
            self.assertNotIn("rnorm(", self._texts[(PROJECT_ROOT / fig_rel).resolve()], f"Random jitter rnorm( banned in {fig_rel}")

        dubia_hardcoded = ("Coastal_Plain_Sand_Matrix", "Piedmont_Upland_Outcrop", "Forty Acre Rock", 'default = "Packera dubia"')
        for rel in (
            "plantmatics/synthesis/discovery/step07_diagnosability_key_utils.R", "plantmatics/synthesis/discovery/step07_lineage_diagnosability.R",
            "plantmatics/figures/synth_plates/step07_diagnosability_figures.R", "plantmatics/figures/synth_plates/step07_diagnosability_single_fig.R",
            "plantmatics/pipeline/campaigns/step07_focal_report_writer.py", "plantmatics/ecology/niche_and_sdm/step05_type_niche_utils.R",
        ):
            txt = self._texts[(PROJECT_ROOT / rel).resolve()]
            for tok in dubia_hardcoded:
                self.assertNotIn(tok, txt, f"Hardcoded focal-species label {tok} banned in {rel}")

        for rel, req_toks in (
            ("plantmatics/figures/eco_geno_plates/step05a_niche_figures.R", ("^(Ecotype|Morphotype)_", "show_kw_p = !is_post_sel_grp")),
            ("plantmatics/figures/shared/pub_high_n_plot_utils.R", ("^(Ecotype|Morphotype)_",)),
            ("plantmatics/figures/eco_geno_plates/step05_sdm_figures.R", ("mask_sdm_raster_terrestrial_5070",)),
            ("plantmatics/figures/eco_geno_plates/step06_tree_tanglegram_utils.R", ("build_cytonuclear_tanglegram_06c",)),
            ("plantmatics/figures/shared/pub_label_math_utils.R", (" < 0.0001", "build_ordination_symbol_key_gg")),
        ):
            txt = self._texts[(PROJECT_ROOT / rel).resolve()]
            for tok in req_toks:
                self.assertIn(tok, txt, f"Missing required figure contract token {tok!r} in {rel}")

    def test_pipeline_performance_rule_and_query_plan_guardrails(self):
        """Enforce pipeline-performance rule, SQLite synchronous=NULL, zero hot iterrows(), and live EXPLAIN QUERY PLAN indexes."""
        import tempfile
        from tests._fixtures._sqlite_test_fixtures import open_cloned_test_db

        perf_rule = PROJECT_ROOT / ".agents" / "rules" / "pipeline-performance.md"
        agents_md = PROJECT_ROOT / "AGENTS.md"
        if perf_rule.is_file() and agents_md.is_file():
            p_txt = perf_rule.read_text(encoding="utf-8")
            self.assertIn("trigger: always_on", p_txt)
            self.assertTrue("\u2013" not in p_txt and "\u2014" not in p_txt)
            self.assertIn(".agents/rules/pipeline-performance.md", agents_md.read_text(encoding="utf-8"))
            skill_p = PROJECT_ROOT / ".agents" / "skills" / "pipeline-contract-audit" / "SKILL.md"
            if skill_p.is_file():
                self.assertIn("Part 3: Stage Performance", skill_p.read_text(encoding="utf-8"))

        bad_sync = [
            f"{p.relative_to(PROJECT_ROOT)}:{i}"
            for p in self._all_files
            if p.suffix == ".R"
            for i, ln in enumerate(self._lines[p], 1)
            if not ln.lstrip().startswith("#") and "RSQLite::SQLite(" in ln and "synchronous = NULL" not in ln
        ]
        self.assertEqual(bad_sync, [], f"All RSQLite::SQLite() connects must pass synchronous = NULL: {bad_sync}")

        bad_view = [
            f"{p.relative_to(PROJECT_ROOT)}:{i}"
            for p in self._all_files
            if p.suffix == ".R" and p.name != "db_r_step06_07_master.R"
            for i, ln in enumerate(self._lines[p], 1)
            if not ln.lstrip().startswith("#") and "SELECT * FROM v_integrative_triage_master WHERE run_id" in ln
        ]
        self.assertEqual(bad_view, [], f"Active .R files must route master-view reads via build_run_scoped_master_view_sql(): {bad_view}")
        master_r_txt = self._texts[(PROJECT_ROOT / "plantmatics/core/r_bridge/db_r_step06_07_master.R").resolve()]
        self.assertIn("build_run_scoped_master_view_sql", master_r_txt)
        self.assertIn("WHERE gla.run_id = $1", master_r_txt)

        for rel in (
            "plantmatics/pipeline/cli/preflight_cohort.py",
            "plantmatics/pipeline/cli/preflight_cohort_helpers.py",
            "plantmatics/harvest/authority/step01_corpus_authority_tiers.py",
            "plantmatics/harvest/authority/step01_outgroup_anchors.py",
            "plantmatics/harvest/spatial/step01_usda_voucher_filter.py",
            "plantmatics/harvest/curation/step01_duplicate_stratifier.py",
            "plantmatics/genomics/ingest/06_ingest_genetic_data.py",
            "plantmatics/genomics/ingest/step06_public_cohort_ingestor.py",
            "plantmatics/harvest/intake/step01_harvester_pagination.py",
        ):
            self.assertNotIn(".iterrows()", self._texts[(PROJECT_ROOT / rel).resolve()], f"Hot loop .iterrows() banned in {rel}")

        with tempfile.TemporaryDirectory() as td:
            conn = open_cloned_test_db(Path(td) / "eqp.sqlite")
            try:
                p_otu = " | ".join(
                    str(r[3]) for r in conn.execute(
                        "EXPLAIN QUERY PLAN SELECT catalogNumber FROM otu_morphometrics WHERE run_id = ? AND species_standardized = ?;",
                        ("r1", "Packera aurea"),
                    ).fetchall()
                )
                p_gla = " | ".join(
                    str(r[3]) for r in conn.execute(
                        "EXPLAIN QUERY PLAN SELECT * FROM (SELECT gla.*, ROW_NUMBER() OVER (PARTITION BY gla.catalogNumber ORDER BY gla.geno_posterior_prob DESC) AS rn FROM genetic_lineage_assignments gla WHERE gla.run_id = ?) WHERE rn = 1;",
                        ("r1",),
                    ).fetchall()
                )
            finally:
                conn.close()
        self.assertIn("idx_otu_morphometrics_run_species", p_otu, f"Expected covering index on otu_morphometrics, got: {p_otu}")
        self.assertIn("SEARCH gla USING INDEX idx_gla_run_", p_gla, f"Expected indexed run_id pushdown on genetic_lineage_assignments, got: {p_gla}")
        self.assertNotIn("SCAN gla", p_gla, f"Unexpected full table scan on genetic_lineage_assignments: {p_gla}")


if __name__ == "__main__":
    unittest.main()
