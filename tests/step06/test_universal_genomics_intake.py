"""Hermetic test suite for Universal Genetic Data Intake across 15+ file formats (`Plantmatics`)."""

from __future__ import annotations

from pathlib import Path
import struct
import tempfile
import unittest

from fastapi.testclient import TestClient
import numpy as np

from plantmatics.genomics.intake.adapters_sequences import parse_ab1_chromatogram
from plantmatics.genomics.intake.canonical_bundle import build_molecular_bundle
from plantmatics.genomics.intake.format_sniffer import scan_genetic_inputs, sniff_genetic_file
from plantmatics.genomics.intake.raw_reads_bridge import inspect_raw_read_files
from plantmatics.gui_backend.app import create_plantmatics_app
from tests._fixtures._sqlite_test_fixtures import open_cloned_test_db


def _make_synthetic_ab1(path: Path, seq: str = "ACGTACGTAC", double_peak_idx: int = 2) -> Path:
    """Build a minimal valid ABIF (`.ab1`) binary chromatogram with a heterozygous double peak."""
    bases = seq.encode("latin1")
    quals = bytes([35] * len(seq))
    fwo = b"GATC"
    plocs = struct.pack(f">{len(seq)}h", *[i * 10 + 5 for i in range(len(seq))])
    n_pts = len(seq) * 10 + 20
    # Channels 9..12 correspond to G, A, T, C
    ch_arrays = {b: [10] * n_pts for b in "GATC"}
    for i, b in enumerate(seq):
        pk = i * 10 + 5
        ch_arrays[b][pk] = 900
        if i == double_peak_idx:
            # Secondary A peak at a G base -> IUPAC 'R'
            ch_arrays["A"][pk] = 500
    tags = [
        ("PBAS", 2, bases),
        ("PCON", 2, quals),
        ("FWO_", 1, fwo),
        ("PLOC", 2, plocs),
        ("DATA", 9, struct.pack(f">{n_pts}h", *ch_arrays["G"])),
        ("DATA", 10, struct.pack(f">{n_pts}h", *ch_arrays["A"])),
        ("DATA", 11, struct.pack(f">{n_pts}h", *ch_arrays["T"])),
        ("DATA", 12, struct.pack(f">{n_pts}h", *ch_arrays["C"])),
    ]
    data_start = 128
    payload_blobs = bytearray()
    dir_entries = bytearray()
    for tag, num, blob in tags:
        if len(blob) <= 4:
            padded = blob.ljust(4, b"\x00")
            entry = tag.encode("latin1") + struct.pack(">ihhii", num, 2, 1, len(blob), len(blob)) + padded + b"\x00\x00\x00\x00"
        else:
            off = data_start + len(payload_blobs)
            payload_blobs.extend(blob)
            entry = tag.encode("latin1") + struct.pack(">ihhiii", num, 2, 1, len(blob), len(blob), off) + b"\x00\x00\x00\x00"
        dir_entries.extend(entry)
    dir_offset = data_start + len(payload_blobs)
    header = bytearray(128)
    header[0:4] = b"ABIF"
    header[4:6] = struct.pack(">h", 101)
    header[14:30] = struct.pack(">iiii", 28, len(tags), len(dir_entries), dir_offset)
    path.write_bytes(bytes(header) + bytes(payload_blobs) + bytes(dir_entries))
    return path


class TestUniversalGenomicsIntake(unittest.TestCase):
    def test_variant_formats_plink_structure_genepop_dartseq_and_usnps(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            # 1. PLINK .ped + .map
            (root / "cohort.map").write_text("1 snp1 0 100\n1 snp2 0 200\n", encoding="utf-8")
            (root / "cohort.ped").write_text(
                "F1 Quercus_alba_1 0 0 0 -9 A A C G\n"
                "F1 Quercus_alba_2 0 0 0 -9 A G C C\n"
                "F1 Quercus_rubra_1 0 0 0 -9 G G G G\n",
                encoding="utf-8",
            )
            b_ped = build_molecular_bundle([root / "cohort.ped"], target_genus="Quercus")
            self.assertIsNotNone(b_ped.variant_matrix)
            self.assertEqual(b_ped.variant_matrix.dosage_mat.shape, (3, 2))

            # 2. PLINK binary .bed/.bim/.fam (SNP-major)
            (root / "bin.fam").write_text("F1 S1 0 0 0 -9\nF1 S2 0 0 0 -9\nF1 S3 0 0 0 -9\n", encoding="utf-8")
            (root / "bin.bim").write_text("1 m1 0 10 A G\n1 m2 0 20 C T\n", encoding="utf-8")
            # Byte per SNP (4 samples packed): S1=00(0.0), S2=10(0.5), S3=11(1.0), pad=00 -> 0b00_11_10_00 = 0x38
            (root / "bin.bed").write_bytes(b"\x6c\x1b\x01\x38\x38")
            b_bed = build_molecular_bundle([root / "bin.bed"])
            self.assertEqual(b_bed.variant_matrix.dosage_mat.shape, (3, 2))
            self.assertAlmostEqual(float(b_bed.variant_matrix.dosage_mat[1, 0]), 0.5, places=4)

            # 3. Polyploid 4-row STRUCTURE file
            (root / "poly.str").write_text(
                "L1 L2\nS1 1 2\nS1 1 2\nS1 2 2\nS1 2 2\nS2 1 1\nS2 1 1\nS2 1 1\nS2 1 1\n",
                encoding="utf-8",
            )
            b_str = build_molecular_bundle([root / "poly.str"])
            self.assertEqual(b_str.variant_matrix.inferred_max_ploidy, 4)
            self.assertTrue(b_str.profile.has_polyploids)

            # 4. GenePop
            (root / "pops.gen").write_text(
                "Plantmatics GenePop\nLoc1, Loc2\nPop\nA1 , 0101 0202\nA2 , 0102 0102\nPop\nB1 , 0202 0101\n",
                encoding="utf-8",
            )
            b_gp = build_molecular_bundle([root / "pops.gen"])
            self.assertEqual(b_gp.variant_matrix.dosage_mat.shape, (3, 2))

            # 5. DArTseq 1-row CSV
            (root / "dart.csv").write_text(
                "AlleleID,SNP,S1,S2,S3\nD1,1:A>G,0,2,1\nD2,2:C>T,1,2,0\n",
                encoding="utf-8",
            )
            b_dart = build_molecular_bundle([root / "dart.csv"])
            self.assertAlmostEqual(float(b_dart.variant_matrix.dosage_mat[1, 0]), 0.5, places=4)

            # 6. ipyrad .usnps
            (root / "rad.usnps").write_text("3 3\nS1 ACG\nS2 RYT\nS3 GTA\n", encoding="utf-8")
            b_usnp = build_molecular_bundle([root / "rad.usnps"])
            self.assertEqual(b_usnp.variant_matrix.dosage_mat.shape, (3, 3))

    def test_sequences_nexus_charset_genbank_ab1_ssr_aflp_trees_and_mixed_merge(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            # NEXUS with CHARSET partitions (nuclear)
            (root / "nuclear_loci.nex").write_text(
                "#NEXUS\nBEGIN DATA;\nDIMENSIONS NTAX=4 NCHAR=12;\nFORMAT DATATYPE=DNA;\nMATRIX\n"
                "Carex_a1 ACGTACGTACGT\nCarex_a2 ACGTACGTACGA\nCarex_b1 TTTTACGTCCCC\nOutgroup_1 GGGGACGTAAAA\n;\nEND;\n"
                "BEGIN SETS;\nCHARSET gene1 = 1-6;\nCHARSET gene2 = 7-12;\nEND;\n",
                encoding="utf-8",
            )
            # GenBank plastid rbcL record
            (root / "plastid_rbcL.gb").write_text(
                "LOCUS       OK123456 24 bp DNA linear PLN\nACCESSION   OK123456\n  ORGANISM  Carex stricta\n"
                "FEATURES             Location/Qualifiers\n"
                "     source          1..24\n                     /organelle=\"plastid:chloroplast\"\n"
                "     CDS             1..24\n                     /gene=\"rbcL\"\n"
                "ORIGIN\n        1 atgtcaccac aaacagagac taaa\n//\n",
                encoding="utf-8",
            )
            # Native AB1 chromatogram with heterozygous G/A -> R double peak at index 2
            ab1_p = _make_synthetic_ab1(root / "Carex_its_trace.ab1", seq="ACGTACGTAC", double_peak_idx=2)
            ab1_aln = parse_ab1_chromatogram(ab1_p)
            self.assertEqual(ab1_aln.compartment, "nrDNA_ITS")
            self.assertIn("R", next(iter(ab1_aln.sequences.values())))

            # Multi-tree gene-tree file
            (root / "hyb_genes.trees").write_text(
                "(Carex_a1:0.1,Carex_a2:0.1,(Carex_b1:0.2,Outgroup_1:0.3)95:0.1);\n"
                "(Carex_a1:0.1,Carex_a2:0.1,(Carex_b1:0.2,Outgroup_1:0.3)88:0.1);\n"
                "(Carex_a1:0.1,Carex_a2:0.1,(Carex_b1:0.2,Outgroup_1:0.3)92:0.1);\n",
                encoding="utf-8",
            )
            # Polyploid SSR microsatellite table
            (root / "carex_ssr.csv").write_text(
                "sample_id,Loc1,Loc2\nCarex_a1,140/142/146,200/204\nCarex_a2,140/142,200/204\nCarex_b1,150/154/158/160,212/216\n",
                encoding="utf-8",
            )
            b_ssr = build_molecular_bundle([root / "carex_ssr.csv"], target_genus="Carex")
            self.assertIsNotNone(b_ssr.distance_matrix)
            self.assertEqual(b_ssr.distance_matrix.metric, "bruvo_ssr")
            self.assertEqual(b_ssr.variant_matrix.inferred_max_ploidy, 4)

            # AFLP binary + Q-matrix + Cytology
            (root / "carex_aflp.csv").write_text(
                "sample_id,b1,b2,b3,b4,b5,b6\nS1,1,1,0,0,1,0\nS2,1,1,0,0,1,1\nS3,0,0,1,1,0,1\n",
                encoding="utf-8",
            )
            b_aflp = build_molecular_bundle([root / "carex_aflp.csv"])
            self.assertEqual(b_aflp.distance_matrix.metric, "jaccard_aflp")

            # Mixed merge across nuclear NEXUS + plastid GenBank + trees + cytology
            (root / "cyto.csv").write_text("sample_id,species_standardized,ploidy_level,2n\nCarex_a1,Carex alpha,4,68\n", encoding="utf-8")
            stage = root / "staged"
            mixed = build_molecular_bundle(
                [root / "nuclear_loci.nex", root / "plastid_rbcL.gb", root / "hyb_genes.trees", root / "cyto.csv"],
                target_genus="Carex", stage_dir=stage,
            )
            self.assertIn("multi_compartment", mixed.profile.capabilities)
            self.assertIn("multi_gene_trees", mixed.profile.capabilities)
            self.assertTrue(mixed.profile.has_outgroup)
            self.assertTrue((stage / "parsed_genomic_samples.csv").is_file())
            self.assertTrue((stage / "alignments_manifest.json").is_file())

    def test_raw_reads_hpc_advisory_above_20_files_and_fastapi_routes(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            fq_dir = root / "reads"
            fq_dir.mkdir()
            for i in range(1, 12):
                for mate in (1, 2):
                    (fq_dir / f"S{i:02d}_R{mate}.fastq").write_text(f"@r{i}\nACGT\n+\nIIII\n", encoding="utf-8")
            detected = scan_genetic_inputs([fq_dir])
            raw_plan = inspect_raw_read_files(detected)
            self.assertEqual(raw_plan.n_raw_files, 22)
            self.assertEqual(len(raw_plan.groups), 11)
            self.assertTrue(raw_plan.hpc_advisory)
            self.assertIn("HPC", raw_plan.hpc_advisory_message)

            # FastAPI routes end-to-end: catalog, demo-load, sample-map role toggle, and plan save
            db_path = root / "genomics_api.sqlite"
            open_cloned_test_db(db_path).close()
            app = create_plantmatics_app(workspace_root=root, db_path=db_path)
            client = TestClient(app)

            r_cat = client.get("/api/v2/genomics/analyses")
            self.assertEqual(r_cat.status_code, 200)
            cat_body = r_cat.json()
            self.assertEqual(len(cat_body["catalog"]), 21)
            self.assertEqual(len(cat_body["bundled_bio_toolchain"]), 8)

            # Legacy synthetic /demo-load endpoint must be gone (404)
            self.assertEqual(client.post("/api/v2/genomics/demo-load", json={"target_genus": "Quercus"}).status_code, 404)

            # Stage real public NCBI GenBank FASTA, empirical VCF, and CCDB cytology CSV into active study
            import shutil
            st_dir = root / "studies" / "quercus_geno_test"
            real_q = Path(__file__).resolve().parents[2] / "data" / "tutorial_raw_inputs" / "quercus_syngameon"
            shutil.copytree(real_q / "genomics", st_dir / "data" / "genomics")
            shutil.copytree(real_q / "cytology", st_dir / "data" / "cytology")
            app.state.active_study = {"study_id": "quercus_geno_test", "study_dir": str(st_dir), "db_path": str(db_path), "target_genus": "Quercus", "bauplan_id": "woody_simple_branch"}

            r_demo = client.post("/api/v2/genomics/sync-active-study", json={"target_genus": "Quercus"})
            self.assertEqual(r_demo.status_code, 200, r_demo.text)
            demo_body = r_demo.json()
            self.assertGreaterEqual(len(demo_body["profile"]["files"]), 3)
            self.assertGreaterEqual(demo_body["profile"]["n_samples"], 4)

            r_plan = client.post("/api/v2/genomics/plan", json={"preset_id": "fast_triage"})
            self.assertEqual(r_plan.status_code, 200)
            self.assertLess(r_plan.json()["plan"]["n_selected"], 10)
            self.assertTrue(Path(r_plan.json()["plan_path"]).is_file())


if __name__ == "__main__":
    unittest.main()
