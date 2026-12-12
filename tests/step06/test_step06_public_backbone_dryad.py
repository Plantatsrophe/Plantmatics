#!/usr/bin/env python3
"""
Step 06 tests for public Packera Dryad/NCBI/SRA/BOLD downloads, bio binary resolution,
orthography and digit-prefix normalization, PhyTop node-tree lookup, organellar containment
gating, Newick MAD & GenBank FASTA rogue-tip/sequence QC, RelTime NEXUS parsing,
focal tree non-shadowing, and public backbone SQLite integration.
"""

from __future__ import annotations

import csv
import hashlib
import importlib
import io
import json
import os
import sqlite3
import sys
import tempfile
import unittest
import zipfile
from pathlib import Path
from unittest import mock

import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from plantmatics.core.config import config as cfg
from plantmatics.core.runtime.io_utils import resolve_bio_binary
from plantmatics.harvest.spatial.step01_biogeography_utils import _canonical_taxon_equiv_key, resolve_eastern_resident_whitelist
from plantmatics.genomics.download import organellar_cytonuclear_utils as ocu_mod
from plantmatics.genomics.download import skim_offtarget_organellar as skim_mod
from plantmatics.genomics.ingest import step06_public_cohort_ingestor as cohort_mod
from tests._fixtures._r_session import rscript_available, run_warm_r_cmd
from tests._fixtures._sqlite_test_fixtures import open_cloned_test_db

INGEST_MOD = importlib.import_module("plantmatics.genomics.ingest.06_ingest_genetic_data")
PUBLIC_DL_MOD = importlib.import_module("plantmatics.genomics.download.download_public_sequences")


class TestStep06PublicBackboneDryad(unittest.TestCase):
    """Tests for Dryad/NCBI/SRA flat staging, orthography, PhyTop lookup, containment/rogue QC, and backbone polarization."""

    def test_download_public_packera_sequences_flat_extraction_and_sha256(self) -> None:
        """Verify mocked Dryad (SHA-256 + nested zip), NCBI nuccore/SRA, BOLD, and bio binary resolution."""
        self.assertIsNone(resolve_bio_binary("nonexistent_bio_binary_xyz_999"))
        self.assertIsNotNone(resolve_bio_binary("python3"))

        class _MockHTTPResponse(io.BytesIO):
            def __enter__(self) -> "_MockHTTPResponse":
                return self

            def __exit__(self, *args: object) -> bool:
                self.close()
                return False

        def _zip_bytes(entries: dict[str, str]) -> bytes:
            buf = io.BytesIO()
            with zipfile.ZipFile(buf, "w", compression=zipfile.ZIP_DEFLATED) as zf:
                for arcname, content in entries.items():
                    zf.writestr(arcname, content.encode("utf-8"))
            return buf.getvalue()

        tree_zip = _zip_bytes({
            "nested/sub/trees/MO_Astral_lpp.tre": "((Packera_dubia:0.05,Packera_schweinitziana:0.05):0.10,Packera_aurea:0.20);\n",
            "nested/sub/trees/ASTRALPro_Astral_lpp.tre": "((Packera_dubia:0.06,Packera_schweinitziana:0.06):0.10,Packera_aurea:0.20);\n",
        })
        phytop_zip = _zip_bytes({"nested/phytop/MO_PhyTop.tsv": "taxon\tils\tih\nPackera dubia\t0.18\t0.06\nPackera schweinitziana\t0.14\t0.04\n"})
        align_zip = _zip_bytes({
            "nested/plastomes/18complete_Packera_plastomes.fasta": ">MK001|Packera_dubia\n" + ("ATGCTAGCTGATCGATCGTA" * 7) + "\n",
            "nested/loci/LOC101.fasta": ">Packera_dubia\n" + ("ATGCTAGCTGATCGATCGTA" * 6) + "\n>Packera_aurea\n" + ("ATGCTAGCTGATCGATCGTG" * 6) + "\n>Packera_obovata\n" + ("ATGCTAGCTGATCGATCGTT" * 6) + "\n",
        })
        zip_payloads = {"101": ("speciestree_files.zip", tree_zip), "102": ("PhyTop_results.zip", phytop_zip), "103": ("alignment_files.zip", align_zip)}

        versions_json = json.dumps({"_embedded": {"stash:versions": [{"versionNumber": 1, "_links": {"self": {"href": "/api/v2/versions/999"}}}]}}).encode("utf-8")
        files_json = json.dumps({"_embedded": {"stash:files": [
            {"id": int(fid), "path": fname, "size": len(zbytes), "digestType": "sha-256", "digest": hashlib.sha256(zbytes).hexdigest(), "_links": {"stash:download": {"href": f"/api/v2/files/{fid}/download"}}}
            for fid, (fname, zbytes) in zip_payloads.items()
        ]}}).encode("utf-8")
        ncbi_nuccore_fasta = (
            ">NC_0001 Senecio tomentosus chloroplast, complete genome\n" + ("ACGTACGTACGTATCG" * 8) + "\n"
            ">MT_0002 Packera aurea internal transcribed spacer 1\n" + ("TGCATGCATGCATAGC" * 8) + "\n"
            ">JX_0003 Senecio tomentosus granule-bound starch synthase (waxy) gene\n" + ("GGCCAATTAAGGCCTT" * 8) + "\n"
        ).encode("utf-8")
        ena_tsv = "run_accession\tsample_accession\tscientific_name\tlibrary_name\tfastq_ftp\tfastq_bytes\nSRR22900001\tSAMN00000001\tPackera dubia\t4625\tftp.sra.ebi.ac.uk/vol1/fastq/SRR229/001.fastq.gz\t1024000\n".encode("utf-8")
        sra_runinfo_csv = "Run,BioProject,Sample,ScientificName,LibraryName,download_path,size_MB\nSRR22900002,PRJNA978568,SAMN00000002,Packera schweinitziana,4626,sra-pub-run-odp.s3.amazonaws.com/SRR22900002,12\n".encode("utf-8")
        biosample_xml = (
            '<BioSampleSet><BioSample accession="SAMN00000001"><Attributes>'
            '<Attribute attribute_name="specimen_voucher">NCU:001234</Attribute>'
            '<Attribute attribute_name="collected_by">A. Weakley</Attribute>'
            '</Attributes></BioSample></BioSampleSet>'
        ).encode("utf-8")
        bold_fasta = ">BOLD_01|Packera schweinitziana|ITS2\n" + ("ACGTGCATGCAT" * 11) + "\n"

        def _mock_open_url(req_or_url: object, data: object = None, timeout: object = 60) -> _MockHTTPResponse:
            _ = (data, timeout)
            url = req_or_url.full_url if hasattr(req_or_url, "full_url") else str(req_or_url)
            if "/datasets/" in url and url.endswith("/versions"):
                return _MockHTTPResponse(versions_json)
            if "/versions/999/files" in url:
                return _MockHTTPResponse(files_json)
            for fid, (_, zbytes) in zip_payloads.items():
                if f"/api/v2/files/{fid}/download" in url:
                    return _MockHTTPResponse(zbytes)
            if "esearch.fcgi" in url and "db=nuccore" in url:
                return _MockHTTPResponse(json.dumps({"esearchresult": {"count": "3", "idlist": ["101", "102", "103"]}}).encode("utf-8"))
            if "efetch.fcgi" in url and "db=nuccore" in url:
                return _MockHTTPResponse(ncbi_nuccore_fasta)
            if "ebi.ac.uk/ena/portal/api/filereport" in url:
                return _MockHTTPResponse(ena_tsv if "PRJNA907383" in url else b"")
            if "esearch.fcgi" in url and "db=sra" in url:
                return _MockHTTPResponse(json.dumps({"esearchresult": {"idlist": ["502"] if "PRJNA978568" in url else []}}).encode("utf-8"))
            if "efetch.fcgi" in url and "db=sra" in url:
                return _MockHTTPResponse(sra_runinfo_csv)
            if "efetch.fcgi" in url and "db=biosample" in url:
                return _MockHTTPResponse(biosample_xml)
            if "portal.boldsystems.org/api/query" in url:
                return _MockHTTPResponse(bold_fasta.encode("utf-8"))
            raise AssertionError(f"Unexpected unmocked network URL in offline test: {url}")

        def _mock_opener_open(self_opener: object, fullurl: object, data: object = None, timeout: object = 60) -> _MockHTTPResponse:
            _ = self_opener
            return _mock_open_url(fullurl, data=data, timeout=timeout)

        with tempfile.TemporaryDirectory() as td:
            geno_dir = Path(td) / "genomics"
            with (
                mock.patch.dict(os.environ, {"DRYAD_API_TOKEN": "test_dryad_token", "NCBI_API_KEY": "test_ncbi_key"}),
                mock.patch("urllib.request.urlopen", side_effect=_mock_open_url),
                mock.patch("urllib.request.OpenerDirector.open", new=_mock_opener_open),
            ):
                summary = PUBLIC_DL_MOD.download_public_sequences(genomics_dir=geno_dir)

            self.assertEqual(summary["dryad_status"], "downloaded")
            self.assertEqual({p.name for p in geno_dir.iterdir() if p.is_dir()}, {"public_nuclear_backbone", "public_phytop_conflict", "public_organellar_and_loci", "public_catalogs"})
            self.assertEqual([p for p in geno_dir.iterdir() if p.is_file()], [])
            expected_rel = {
                "public_nuclear_backbone/public_packera_MO_Astral_lpp.tre", "public_nuclear_backbone/public_packera_ASTRALPro_Astral_lpp.tre",
                "public_nuclear_backbone/public_packera_hybseq_loci.tar.gz", "public_nuclear_backbone/public_packera_paralog_reference.fasta",
                "public_phytop_conflict/public_packera_PhyTop_MO.tsv", "public_organellar_and_loci/public_packera_18complete_plastomes.fasta",
                "public_organellar_and_loci/public_packera_plastomes_and_cpdna.fasta", "public_organellar_and_loci/public_packera_its_ets.fasta",
                "public_organellar_and_loci/public_packera_waxy_nuclear.fasta", "public_organellar_and_loci/public_packera_bold_barcodes.fasta",
                "public_catalogs/public_packera_sra_runs.csv", "public_catalogs/public_packera_dryad_manifest.json", "public_catalogs/public_packera_sources_manifest.json",
            }
            actual_rel = {p.relative_to(geno_dir).as_posix() for p in geno_dir.rglob("*") if p.is_file()}
            self.assertTrue(expected_rel.issubset(actual_rel), f"Missing downloaded files: {expected_rel - actual_rel}")
            self.assertIn("Packera_dubia", (geno_dir / "public_organellar_and_loci" / "public_packera_plastomes_and_cpdna.fasta").read_text(encoding="utf-8"))
            self.assertIn("Packera_dubia", (geno_dir / "public_organellar_and_loci" / "public_packera_waxy_nuclear.fasta").read_text(encoding="utf-8"))
            sra_txt = (geno_dir / "public_catalogs" / "public_packera_sra_runs.csv").read_text(encoding="utf-8")
            self.assertTrue("SRR22900001" in sra_txt and "SRR22900002" in sra_txt and "NCU:001234" in sra_txt and "A. Weakley" in sra_txt)

    def test_public_reference_files_only_stay_noop_no_payload(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            geno_dir, out_dir = tmp / "genomics", tmp / "parsed_out"
            pub_rel = (
                "public_nuclear_backbone/public_packera_MO_Astral_lpp.tre", "public_nuclear_backbone/public_packera_MO_concat_best.fasta",
                "public_organellar_and_loci/public_packera_18complete_plastomes.fasta", "public_catalogs/public_packera_sra_runs.csv",
                "public_catalogs/public_packera_dryad_manifest.json", "public_organellar_and_loci/public_packera_bold_barcodes.fasta",
            )
            for rp in pub_rel:
                dst = geno_dir / rp
                dst.parent.mkdir(parents=True, exist_ok=True)
                dst.write_text("placeholder\n", encoding="utf-8")
            assets = INGEST_MOD.discover_genomic_inputs(geno_dir)
            self.assertFalse(assets.has_genetic_payload)
            self.assertEqual({p.name for p in assets.public_reference_files}, {Path(rp).name for rp in pub_rel})
            self.assertEqual(INGEST_MOD.run_genomic_ingestion(genomics_dir=geno_dir, out_dir=out_dir)["status"], "skipped_empty")
            self.assertEqual(len([p for p in geno_dir.rglob("*") if p.is_file()]), len(pub_rel))

    def test_genomic_naming_audit_parsers_orthography_and_outgroup_mad_qc(self) -> None:
        self.assertIn("Packera millefolium", cfg.CANONICAL_CIS_MISSISSIPPI_PACKERA_SPECIES)
        self.assertIn("Packera memmingeri", cfg.CANONICAL_CIS_MISSISSIPPI_PACKERA_SPECIES)
        self.assertEqual(_canonical_taxon_equiv_key("Packera millefolia"), "packera millefolium")
        self.assertIn("Packera millefolium", resolve_eastern_resident_whitelist())

        og = INGEST_MOD.parse_sample_code("EREHIENCS1M")
        self.assertEqual((og["taxon_code"], og["species_standardized"], og["population_id"], og["replicate_pair_id"], og["replicate_suffix"]), ("EREHIE", "Erechtites hieraciifolius", "NCS1", "EREHIENCS1", "M"))
        self.assertEqual(INGEST_MOD.parse_sample_code("EREHIE1-NCS1P")["species_standardized"], "Erechtites hieraciifolius")
        self.assertEqual((INGEST_MOD._normalize_event_date_part("3rd August 2020"), INGEST_MOD._normalize_event_date_part("August 3rd, 2020")), ("2020-08-03", "2020-08-03"))
        keys = INGEST_MOD._extract_meta_exsiccatae_keys({"collector": "Brandon Fuller", "Collector_ID": "21", "eventDate": "3rd August 2020"})
        self.assertTrue(any("21" in k and "2020-08-03" in k for k in keys))
        self.assertEqual(INGEST_MOD._canonical_taxon_equiv_key("Packera millefolia"), INGEST_MOD._canonical_taxon_equiv_key("Packera millefolium"))
        self.assertEqual(INGEST_MOD._canonical_taxon_equiv_key("Packera memmingeri"), INGEST_MOD._canonical_taxon_equiv_key("Packera \u00d7memmingeri"))

        nwk_qc = "((Packera_dubia_acc1:0.020,Packera_dubia_acc2:0.028):0.02,((Packera_aurea:0.022,Packera_obovata:0.024):0.02,(Packera_anonyma:0.025,Packera_paupercula:0.026):0.02):0.02,Packera_rogue:0.950,Erechtites_hieraciifolius:0.950);\n"
        tl, _sp, _cp, tip_hdrs = cohort_mod._parse_newick_tips_and_dists(nwk_qc)
        self.assertEqual(set(tip_hdrs.get("Packera dubia", [])), {"Packera_dubia_acc1", "Packera_dubia_acc2"})
        kept = cohort_mod._mad_screen_tips(tl)
        kept_norm = {str(k).replace("_", " ").lower() for k in kept}
        self.assertTrue(any("erechtites" in k for k in kept_norm) and not any("rogue" in k for k in kept_norm) and any("dubia" in k for k in kept_norm))
        if any("acc1" in str(k).lower() for k in tl):
            self.assertTrue({"Packera_dubia_acc1", "Packera_dubia_acc2"}.issubset(kept))

        with tempfile.TemporaryDirectory(prefix="packera_audit_nom_") as tmp:
            gdir = Path(tmp) / "genomics"; gdir.mkdir(parents=True)
            fcsv = Path(tmp) / "Packera_Field_Specimen_Database.csv"
            fcsv.write_text("Collector_ID,Collector,EventDate,Taxon\n21,Brandon Fuller,3rd August 2020,Packera millefolia\n", encoding="utf-8")
            parsed_field = json.dumps(INGEST_MOD._parse_field_metadata([fcsv]), default=str)
            self.assertTrue("2020-08-03" in parsed_field and "21" in parsed_field)
            (gdir / "vcfref_packera_rm.txt.fasta").write_text("".join(f">{q}\nATGCATGCATGCATGCATGC\n" for q in ("75949_5", "82071_300", "49275_9", "16157_6", "52797_44", "68356_89", "49053_5")), encoding="utf-8")
            (gdir / "vcfref_packera_blast.txt").write_text(
                "Query= 75949_5\n>ref|NC_1| Packera chloroplast complete genome\nQuery= 52797_44\n>ref|XM_1| 26S proteasome non-ATPase subunit\n"
                "Query= 68356_89\n>ref|XM_2| 40S ribosomal protein S3\nQuery= 49053_5\n>ref|XM_3| probable plastid-lipid protein, chloroplastic-like\n"
                "Locus:\t82071_300\thas a significant blast hit:\t>gb|M1| Senecio chloroplast psbA gene\n"
                "Locus:\t16157_6\thas a significant blast hit:\t>gb|L1| Packera 28S ribosomal RNA gene\n"
                "49275_9\tref|NC_2|\t100\t122\t0\t0\t1\t122\t1\t122\t1e-50\t200\tPackera rbcL chloroplast gene\n", encoding="utf-8",
            )
            cp_s, its_s, _ = skim_mod._collect_organellar_seeds(gdir)
            self.assertTrue({"75949_5", "82071_300", "49275_9"}.issubset(cp_s) and {"49053_5", "52797_44", "68356_89"}.isdisjoint(cp_s) and "16157_6" in its_s and {"52797_44", "68356_89"}.isdisjoint(its_s))
            self.assertEqual(skim_mod._extract_species_from_seed_key("AF161693.1|Packera_sp Senecio loratifolius"), "Packera loratifolia")
            by_id = {r["genetic_sample_id"]: r for r in skim_mod._detect_cytonuclear_discordance({"PACAURFK1M": "C1", "EREHIENCS1M": "C1"}, {})}
            self.assertEqual((by_id["EREHIENCS1M"]["nuclear_taxon"], by_id["EREHIENCS1M"]["cytonuclear_discordant"]), ("Erechtites hieraciifolius", 0))

    def test_public_backbone_digit_prefix_phytop_containment_and_rogue_qc(self) -> None:
        """Verify Dryad routing, .env defaults, Python containment gate, and Warm-R PhyTop/containment/rogue/RelTime QC."""
        self.assertEqual(PUBLIC_DL_MOD._route_dryad_file(Path("PhyTop_results/MO_phytop.info.tsv"), "PhyTop_results.zip"), "public_packera_PhyTop_MO.tsv")
        self.assertEqual(PUBLIC_DL_MOD._route_dryad_file(Path("PhyTop_results/MO_phytop.tree"), "PhyTop_results.zip"), "public_packera_PhyTop_MO.tre")
        self.assertEqual(PUBLIC_DL_MOD._route_dryad_file(Path("PhyTop_results/ASTRAL-Pro_phytop.info.tsv"), "PhyTop_results.zip"), "public_packera_PhyTop_ASTRALPro.tsv")
        self.assertEqual(PUBLIC_DL_MOD._route_dryad_file(Path("RelTime_trees/S1outTest-HybPiper-df_nexus.tre"), "RelTime_trees.zip"), "public_packera_RelTime_S1outTest-HybPiper-df_nexus.tre")
        self.assertIsNone(PUBLIC_DL_MOD._route_dryad_file(Path("__MACOSX/PhyTop_results/._MO_phytop.tree"), "PhyTop_results.zip"))

        rng = np.random.default_rng(202611)
        ref_aur = "".join(rng.choice(list("ACGT"), size=160).tolist())
        noisy_q = ref_aur[:47] + "".join(rng.choice(list("ACGT"), size=113).tolist())
        self.assertEqual(ocu_mod.match_best_public_lineage_with_metrics(noisy_q, {"MK1 Packera aurea": ref_aur})[0], "")

        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            dotenv_file = tmp / ".env"
            dotenv_file.write_text("DRYAD_CLIENT_ID=dotenv_cid\nexport DRYAD_CLIENT_SECRET='dotenv_csec'\n", encoding="utf-8")
            with mock.patch.dict(os.environ, {"DRYAD_API_TOKEN": "keep_existing"}, clear=True):
                PUBLIC_DL_MOD._load_dotenv_defaults([dotenv_file])
                self.assertEqual((os.environ.get("DRYAD_API_TOKEN"), os.environ.get("DRYAD_CLIENT_ID"), os.environ.get("DRYAD_CLIENT_SECRET")), ("keep_existing", "dotenv_cid", "dotenv_csec"))

            if not rscript_available():
                self.skipTest("Rscript unavailable or PLANTMATICS_FAST_AUDIT=1")

            geno_dir, out_dir = tmp / "genomics", tmp / "out"
            geno_c, out_c = tmp / "geno_cont", tmp / "out_cont"
            geno_rg, out_rg = tmp / "geno_rogue", tmp / "out_rogue"
            for d in (geno_dir, out_dir, geno_c / "public_organellar_and_loci", out_c, geno_rg / "public_reltime_trees", out_rg):
                d.mkdir(parents=True, exist_ok=True)
            (geno_dir / "public_packera_MO_Astral_lpp.tre").write_text("(((Packera_2aurea:0.02,Packera_2obovata:0.02):0.05,Packera_dubia:0.07):0.15,Senecio_vulgaris:0.22);\n", encoding="utf-8")
            (geno_dir / "public_packera_PhyTop_MO.tre").write_text("(((Packera_2aurea:0.02,Packera_2obovata:0.02)N4:0.05,Packera_dubia:0.07)N3:0.15,Senecio_vulgaris:0.22);\n", encoding="utf-8")
            (geno_dir / "public_packera_PhyTop_MO.tsv").write_text("node\tILS_index\tIH_index\nN4\t0.92\t0.04\nN3\t0.85\t0.11\n", encoding="utf-8")
            (geno_c / "public_organellar_and_loci" / "public_packera_18complete_plastomes.fasta").write_text(f">MK_AUR Packera aurea\n{ref_aur}\n", encoding="utf-8")
            (geno_c / "public_organellar_and_loci" / "skimmed_plastid_consensus.fasta").write_text(f">S_HQ|clade=cp_1\n{ref_aur}\n>S_NOISY|clade=cp_2\n{noisy_q}\n", encoding="utf-8")

            r_script = tmp / "check_backbone_phytop_containment_rogue.R"
            r_script.write_text(
                f"""
if (!exists(".align_packera_orthography", mode = "function")) source("plantmatics/genomics/phylo/genomic_triage_utils.R")
got <- .normalize_public_packera_taxon(c("Emilia 2fosbergii", "AF161693.1|Packera_sp Senecio loratifolius", "L33238.1|Senecio strepthanthifolius", "Packera millefolia", "Packera memmingeri", "Packera \u00d7memmingeri", "Packera sp.", "Packera cf. aurea", "Packera sp. nov."))
stopifnot(identical(got, c("Emilia fosbergii", "Packera loratifolia", "Packera streptanthifolia", "Packera millefolium", "Packera xmemmingeri", "Packera xmemmingeri", "", "", "Packera sp. nov.")))
tr <- ape::read.tree(text = "((Packera_millefolium:1,Packera_xmemmingeri:1):1,(Packera_aurea:1,Packera_cana:3):1);")
tr$tip.label <- .normalize_public_packera_taxon(tr$tip.label)
bg <- select_backbone_guided_outgroup(c("Packera millefolia", "Packera memmingeri", "Packera aurea", "Packera cana"), NULL, list(trees = list(MO = tr)))
stopifnot(!is.null(bg), bg$outgroup == "Packera cana", all(c("Packera millefolia", "Packera memmingeri", "Packera aurea") %in% bg$tree_order))
stopifnot(identical(.align_packera_orthography(c("Packera millefolium", "Packera xmemmingeri"), c("Packera millefolia", "Packera memmingeri")), c("Packera millefolia", "Packera memmingeri")))

df <- data.frame(genetic_sample_id = c("S1", "S2", "S3", "S4"), species_standardized = c("Packera aurea", "Packera obovata", "Packera dubia", "Senecio vulgaris"), stringsAsFactors = FALSE)
res <- evaluate_public_backbone_and_organellar(df, {json.dumps(str(geno_dir))}, {json.dumps(str(out_dir))})
cdf <- res$concordance_df
stopifnot(all(cdf$in_mo_backbone), cdf$normalized_taxon[cdf$taxon == "Senecio vulgaris"] == "Senecio vulgaris")
stopifnot(identical(cdf$public_backbone_clade[cdf$taxon == "Packera aurea"], "MO:Packera aurea+Packera obovata"), identical(cdf$public_backbone_clade[cdf$taxon == "Packera obovata"], "MO:Packera aurea+Packera obovata"))
stopifnot(file.exists(file.path({json.dumps(str(out_dir))}, "public_backbone_patristic_matrix.csv")))
stopifnot(abs(cdf$public_phytop_ils_index[cdf$taxon == "Packera aurea"] - 0.92) < 1e-4, abs(cdf$public_phytop_ih_index[cdf$taxon == "Packera aurea"] - 0.04) < 1e-4, abs(cdf$public_phytop_ils_index[cdf$taxon == "Packera dubia"] - 0.85) < 1e-4, abs(cdf$public_phytop_ih_index[cdf$taxon == "Packera dubia"] - 0.11) < 1e-4)

# MAD rogue-tip screening (Erechtites + Jacobaea outgroups preserved; rogue ingroups pruned)
tr_mad <- ape::read.tree(text = "((Packera_dubia_acc1:0.02,Packera_dubia_acc2:0.028):0.02,((Packera_aurea:0.022,Packera_obovata:0.024):0.02,(Packera_anonyma:0.025,Packera_paupercula:0.026):0.02):0.02,Packera_rogue:0.95,Erechtites_hieraciifolius:0.95);")
qc_mad <- screen_public_tree_rogue_tips(tr_mad, tree_label = "mad_test")
stopifnot("Erechtites_hieraciifolius" %in% qc_mad$tree$tip.label, !("Packera_rogue" %in% qc_mad$tree$tip.label), all(c("Packera_dubia_acc1", "Packera_dubia_acc2") %in% qc_mad$tree$tip.label))
tr_jac <- ape::read.tree(text = "((((((Packera_aurea:0.008,Packera_dubia:0.010):0.006,(Packera_paupercula:0.007,Packera_pseudaurea:0.012):0.005):0.004,(Packera_obovata:0.009,Packera_schweinitziana:0.011):0.006):0.005,(Packera_plattensis:0.006,Packera_tomentosa:0.014):0.007):0.005,Packera_anonyma:0.450):0.050,Jacobaea_vulgaris:0.180);")
qc_jac <- screen_public_tree_rogue_tips(tr_jac)
tr_jc <- if (inherits(qc_jac, "phylo")) qc_jac else qc_jac$tree
stopifnot(inherits(tr_jc, "phylo"), length(tr_jc$tip.label) == 9L, !("Packera anonyma" %in% gsub("_", " ", tr_jc$tip.label)), "Jacobaea vulgaris" %in% gsub("_", " ", tr_jc$tip.label))

# Organellar >=0.80 & >=80 11-mers containment gate + discordance preservation
ev_c <- evaluate_public_backbone_and_organellar(data.frame(genetic_sample_id = c("S_HQ", "S_NOISY"), species_standardized = c("Packera aurea", "Packera dubia"), stringsAsFactors = FALSE), {json.dumps(str(geno_c))}, {json.dumps(str(out_c))})
pl <- ev_c$placement_df
hq_r <- pl[pl$genetic_sample_id == "S_HQ", , drop = FALSE]; ns_r <- pl[pl$genetic_sample_id == "S_NOISY", , drop = FALSE]
stopifnot(nrow(hq_r) == 1L, as.integer(hq_r$containment_gate_pass[1L]) == 1L, identical(ev_c$public_plastome_match[1L], "Packera aurea"))
stopifnot(is.na(ev_c$public_plastome_match[2L]) || !nzchar(ev_c$public_plastome_match[2L]), as.integer(ns_r$containment_gate_pass[1L]) == 0L, ns_r$kmer_containment[1L] < 0.80, ns_r$n_shared_11mers[1L] < 80L)
aud <- data.frame(genetic_sample_id = c("S_NOISY", "S_CLEAN"), species_standardized = c("Packera dubia", "Packera dubia"), plastid_clade = c("cp_1", "cp_2"), cytonuclear_discordant = c(1L, 0L), public_plastome_match = c("Packera aurea", "Packera dubia"), public_its_match = c("Packera dubia", "Packera dubia"), waxy_lineage_match = c("Packera dubia", "Packera dubia"), geno_predicted_taxon = c("Packera dubia", "Packera dubia"), geno_posterior_prob = c(0.96, 0.96), is_geno_admixed = c(0L, 0L), stringsAsFactors = FALSE)
noisy_pl <- data.frame(genetic_sample_id = c("S_NOISY", "S_CLEAN"), locus = c("plastid", "plastid"), best_match_taxon = c("Packera aurea", "Packera aurea"), kmer_containment = c(0.25, 0.25), n_shared_11mers = c(30L, 30L), containment_gate_pass = c(0L, 0L), stringsAsFactors = FALSE)
rec_c <- reconcile_step06_cytonuclear_discordance(aud, placement_df = noisy_pl)
stopifnot(is.na(rec_c$public_plastome_match[1L]) || !nzchar(rec_c$public_plastome_match[1L]), as.integer(rec_c$cytonuclear_discordant[1L]) == 1L, as.integer(rec_c$cytonuclear_discordant[2L]) == 0L)

# FASTA k-mer rogue screening (FN999999 contaminant + JQ999999 mislabeled) + RelTime NEXUS parsing
dna_b <- c("A", "C", "G", "T"); rot <- c(A = "C", C = "G", G = "T", T = "A")
mut_k <- function(v, ix) {{ v[ix] <- unname(rot[v[ix]]); v }}
set.seed(20261116L); ab <- sample(dna_b, 400L, replace = TRUE); gb <- mut_k(ab, seq(141L, 400L, by = 2L))
set.seed(99991L); fv <- sample(dna_b, 400L, replace = TRUE)
writeLines(c(sprintf(">OP00000%d Packera aurea\\n%s", 1:4, vapply(c(15L, 45L, 80L, 110L), function(p) paste0(mut_k(ab, c(p, p + 200L)), collapse = ""), character(1L))), sprintf(">OP00001%d Packera glabella\\n%s", 1:3, vapply(c(20L, 55L, 95L), function(p) paste0(mut_k(gb, c(p, p + 200L)), collapse = ""), character(1L))), paste0(">FN999999 Packera lyrata\\n", paste0(fv, collapse = "")), paste0(">JQ999999 Packera aurea\\n", paste0(gb, collapse = ""))), file.path({json.dumps(str(geno_rg))}, "public_packera_its_ets.fasta"))
writeLines(c(">S1", paste0(mut_k(gb, c(35L)), collapse = "")), file.path({json.dumps(str(geno_rg))}, "skimmed_its_consensus.fasta"))
writeLines(c("#NEXUS", "Begin Taxa; Dimensions ntax=7; End;", "Begin Trees;", "  Translate", "    1 Packera_aurea,", "    2 Packera_dubia,", "    3 Packera_obovata,", "    5 Packera_glabella,", "    6 Packera_anonyma,", "    8 Packera_cana,", "    9 Packera_werneriifolia;", "  tree TREE1 = [&R] ((((1:1.0,2[&rate=NA,divtime_95%_CI={{0.5,2.0}}]:1.0):1.0,3:2.0):1.0,5:3.0):1.0,(6:1.5,(8:1.0,9:1.0):0.5):2.5);", "End;"), file.path({json.dumps(str(geno_rg))}, "public_reltime_trees", "public_packera_RelTime_test_nexus.tre"))
bb_rg <- evaluate_public_backbone_and_organellar(data.frame(genetic_sample_id = "S1", catalogNumber = "NCU_S1", species_standardized = "Packera glabella", species_raw = "Packera glabella", stringsAsFactors = FALSE), {json.dumps(str(geno_rg))}, {json.dumps(str(out_rg))})
stopifnot(length(bb_rg$backbone$reltime_trees) == 1L, is.finite(ape::node.depth.edgelength(bb_rg$backbone$reltime_trees[[1L]])[1L]), identical(as.character(bb_rg$public_its_match[1L]), "Packera glabella"))
rg_csv <- file.path({json.dumps(str(out_rg))}, "public_genbank_rogue_audit.csv")
if (!file.exists(rg_csv)) rg_csv <- file.path({json.dumps(str(out_rg))}, "outputs", "genomics", "public_genbank_rogue_audit.csv")
rg_df <- utils::read.csv(rg_csv, stringsAsFactors = FALSE)
has_pair <- function(df_in, tok, rsn) any(vapply(seq_len(nrow(df_in)), function(i) {{ vs <- as.character(unlist(df_in[i, , drop = TRUE])); any(grepl(tok, vs, fixed = TRUE)) && any(vs == rsn) }}, logical(1L)))
stopifnot(ncol(rg_df) == 8L, nrow(rg_df) >= 2L, has_pair(rg_df, "FN999999", "non_homologous_or_contaminant_accession"), has_pair(rg_df, "JQ999999", "mislabeled_genbank_conspecific_outlier"))
cat("BACKBONE_PHYTOP_CONTAINMENT_ROGUE_OK\\n")
""",
                encoding="utf-8",
            )
            proc = run_warm_r_cmd(["Rscript", str(r_script)], stage_key="step06", cwd=PROJECT_ROOT, env={"PYTHONPATH": str(PROJECT_ROOT)}, skip_figures=True)
            self.assertEqual(proc.returncode, 0, f"R backbone/PhyTop/containment/rogue check failed:\n{proc.stdout}\n{proc.stderr}")
            self.assertIn("BACKBONE_PHYTOP_CONTAINMENT_ROGUE_OK", proc.stdout)

    def test_step06_public_backbone_outgroup_and_sqlite_columns(self) -> None:
        """Verify focal tree non-shadowing, public backbone outgroup polarization, and 6 SQLite columns (skip_figures=True)."""
        if not rscript_available():
            self.skipTest("Rscript unavailable or PLANTMATICS_FAST_AUDIT=1")

        def _seq(seed_int: int, length: int = 120) -> str:
            return "".join(np.random.default_rng(seed_int).choice(list("ACGT"), size=length).tolist())

        cp_dub, cp_aur, its_dub, its_aur, waxy_dub, waxy_aur = (_seq(303101 + i) for i in range(6))
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            geno_dir, parsed_dir, out_dir, tables_dir, figs_dir = tmp / "genomics", tmp / "parsed", tmp / "step06_out", tmp / "tables", tmp / "figures"
            for d in (geno_dir, parsed_dir, out_dir, tables_dir, figs_dir):
                d.mkdir(parents=True, exist_ok=True)
            db_path, run_id = tmp / "data" / "plantmatics.sqlite", "run_5563"

            sample_defs = [
                ("PACTOMSCG1M", "NCU_DUB_1", "Packera dubia", 35.12, -79.22, [1, 1, 1, 1, 0, 0, 0, 0, 1, 1, 0.5, 0, 0, 0, 0, 0, 0.5, 0, 0, 0, 0, 0, 0, 0]),
                ("PACTOMVAL2M", "NCU_DUB_2", "Packera dubia", 35.14, -79.19, [1, 1, 1, 0.5, 0, 0, 0, 0, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0.5, 0, 0, 0, 0, 0, 0]),
                ("PACSCHNCB1M", "NCU_SCH_1", "Packera schweinitziana", 35.82, -82.91, [0.5, 0, 0, 0, 1, 1, 1, 1, 1, 0.5, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]),
                ("PACSCHNCB2M", "NCU_SCH_2", "Packera schweinitziana", 35.85, -82.88, [0, 0.5, 0, 0, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]),
                ("PACMILVAL1M", "NCU_MIL_1", "Packera millefolium", 35.91, -82.11, [0, 0, 0, 0, 0.5, 0, 0, 0, 1, 1, 0, 0, 1, 1, 1, 1, 0.5, 0, 0, 0, 0, 0, 0, 0]),
                ("PACMILMIT1M", "NCU_MIL_2", "Packera millefolium", 35.93, -82.13, [0, 0, 0, 0, 0, 0.5, 0, 0, 1, 0.5, 0, 0, 1, 1, 1, 1, 0, 0.5, 0, 0, 0, 0, 0, 0]),
                ("PACAURFK1M", "NCU_AUR_1", "Packera aurea", 35.60, -81.90, [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 0.5]),
                ("PACAURFK2M", "NCU_AUR_2", "Packera aurea", 35.63, -81.87, [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 0.5, 1]),
            ]
            conn = open_cloned_test_db(db_path)
            try:
                conn.execute("INSERT INTO pipeline_runs (run_id, run_dir, intraspecific_mode) VALUES (?, ?, 0);", (run_id, str(tmp)))
                for sid, cat, sp, lat, lon, _ in sample_defs:
                    conn.execute("INSERT INTO vouchers (catalogNumber, scientificName, species_standardized, decimalLatitude, decimalLongitude, determiner_tier) VALUES (?, ?, ?, ?, ?, 'Tier_1_Gold');", (cat, sp, sp, lat, lon))
                    conn.execute("INSERT INTO plant_individuals (catalogNumber, plant_individual_id, rosette_centroid_x) VALUES (?, 0, 100.0);", (cat,))
                    conn.execute("INSERT INTO run_active_cohort (run_id, catalogNumber, plant_individual_id, species_standardized, determiner_tier, authority_weight) VALUES (?, ?, 0, ?, 'Tier_1_Gold', 2.0);", (run_id, cat, sp))
                    pub_sp = sp if sid in ("PACTOMSCG1M", "PACAURFK1M") else None
                    conn.execute("INSERT INTO genomic_samples (genetic_sample_id, catalogNumber, linkage_tier, species_standardized, geno_quality_pass, mapped_reads, public_plastome_match, public_its_match, waxy_lineage_match) VALUES (?, ?, 'G1_Direct_Voucher', ?, 1, 450000, ?, ?, ?);", (sid, cat, sp, pub_sp, pub_sp, pub_sp))
                conn.commit()
            finally:
                conn.close()

            loci = [f"L_{i:02d}" for i in range(24)]
            with open(parsed_dir / "allele_dosage_matrix.tsv", "w", encoding="utf-8", newline="") as fh:
                wr = csv.writer(fh, delimiter="\t"); wr.writerow(["genetic_sample_id"] + loci)
                for sid, _, _, _, _, vals in sample_defs:
                    wr.writerow([sid] + [f"{v:.4f}" for v in vals])
            with open(parsed_dir / "parsed_genomic_samples.csv", "w", encoding="utf-8", newline="") as fh:
                wr = csv.writer(fh)
                wr.writerow(["genetic_sample_id", "project_id", "catalogNumber", "linkage_tier", "taxon_code", "taxon_raw", "species_standardized", "population_id", "replicate_pair_id", "replicate_suffix", "is_putative_novel_or_hybrid_query", "decimalLatitude", "decimalLongitude", "hq_reads", "mapped_reads", "pct_mapped", "pct_repetitive", "n_missing_gt", "missing_genotype_rate", "observed_het", "n_called_loci", "geno_quality_pass", "hdplot_retained_loci", "inferred_cytotype", "nquire_delta_logl", "plastid_clade", "its_ribotype", "cytonuclear_discordant"])
                for idx, (sid, cat, sp, lat, lon, _) in enumerate(sample_defs, start=1):
                    wr.writerow([sid, sid, cat, "G1_Direct_Voucher", sid[3:6], sp, sp, f"POP_{idx:02d}", sid[:-1], "M", "0", str(lat), str(lon), "450000", "410000", "91.1", "3.0", "0", "0.00", "0.20", "24", "1", "24", "2x", "1.1", f"cp_{sid[3:6]}", f"ITS_{sid[3:6]}", "0"])

            for rel_sd in ("snpsaurus_nextrad", "public_nuclear_backbone", "public_phytop_conflict", "public_organellar_and_loci"):
                (geno_dir / rel_sd).mkdir(parents=True, exist_ok=True)
            raxml_tree = geno_dir / "snpsaurus_nextrad" / "RAxML_bestTree.test"
            raxml_tree.write_text("(((PACTOMSCG1M:0.01,PACTOMVAL2M:0.01):0.04,(PACSCHNCB1M:0.01,PACSCHNCB2M:0.01):0.04):0.05,(PACMILVAL1M:0.01,PACMILMIT1M:0.01):0.10,(PACAURFK1M:0.01,PACAURFK2M:0.01):0.25);\n", encoding="utf-8")
            mo_tree = geno_dir / "public_nuclear_backbone" / "public_packera_MO_Astral_lpp.tre"
            mo_tree.write_text("(((Packera_dubia:0.04,Packera_schweinitziana:0.04):0.06,Packera_millefolium:0.10):0.15,Packera_aurea:0.25);\n", encoding="utf-8")
            (geno_dir / "public_nuclear_backbone" / "public_packera_ASTRALPro_Astral_lpp.tre").write_text("(((Packera_dubia:0.05,Packera_schweinitziana:0.05):0.06,Packera_millefolium:0.11):0.14,Packera_aurea:0.25);\n", encoding="utf-8")
            (geno_dir / "public_phytop_conflict" / "public_packera_PhyTop_MO.tsv").write_text("taxon\tils_index\tih_index\nPackera dubia\t0.21\t0.08\nPackera schweinitziana\t0.19\t0.05\nPackera millefolium\t0.14\t0.03\nPackera aurea\t0.11\t0.02\n", encoding="utf-8")
            (geno_dir / "public_organellar_and_loci" / "public_packera_18complete_plastomes.fasta").write_text(f">MK_CP_DUB Packera dubia\n{cp_dub}\n>MK_CP_AUR Packera aurea\n{cp_aur}\n", encoding="utf-8")
            (geno_dir / "public_organellar_and_loci" / "public_packera_its_ets.fasta").write_text(f">MT_ITS_DUB Packera dubia\n{its_dub}\n>MT_ITS_AUR Packera aurea\n{its_aur}\n", encoding="utf-8")
            (geno_dir / "public_organellar_and_loci" / "public_packera_waxy_nuclear.fasta").write_text(f">JX_WAXY_DUB Packera dubia\n{waxy_dub}\n>JX_WAXY_AUR Packera aurea\n{waxy_aur}\n", encoding="utf-8")
            (geno_dir / "public_organellar_and_loci" / "skimmed_plastid_consensus.fasta").write_text(f">PACTOMSCG1M|clade=cp_1\n{cp_dub}\n>PACAURFK1M|clade=cp_2\n{cp_aur}\n", encoding="utf-8")
            (geno_dir / "public_organellar_and_loci" / "skimmed_its_consensus.fasta").write_text(f">PACTOMSCG1M|ribotype=ITS_1\n{its_dub}\n>PACAURFK1M|ribotype=ITS_2\n{its_aur}\n", encoding="utf-8")
            (geno_dir / "public_organellar_and_loci" / "skimmed_waxy_consensus.fasta").write_text(f">PACTOMSCG1M|waxy=Waxy_1\n{waxy_dub}\n>PACAURFK1M|waxy=Waxy_2\n{waxy_aur}\n", encoding="utf-8")
            (parsed_dir / "genomic_manifest.json").write_text(json.dumps({"status": "ingested", "n_samples_total": len(sample_defs), "n_loci_retained": 24, "tree_files": [str(mo_tree), str(raxml_tree)]}), encoding="utf-8")

            proc = run_warm_r_cmd(
                ["Rscript", str(PROJECT_ROOT / "plantmatics" / "genomics" / "phylo" / "06_genomic_phylogenomics.R"), "--genomics-dir", str(geno_dir), "--raw-genomics-dir", str(geno_dir), "--parsed-dir", str(parsed_dir), "--out-dir", str(out_dir), "--tables-dir", str(tables_dir), "--figure-a", str(figs_dir / "fig06a.png"), "--figure-b", str(figs_dir / "fig06b.png"), "--figure-c", str(figs_dir / "fig06c.png"), "--run-id", run_id, "--db", str(db_path)],
                stage_key="step06", cwd=PROJECT_ROOT, skip_figures=True,
                env={"PLANTMATICS_DB_PATH": str(db_path), "PLANTMATICS_GENOMICS_DIR": str(geno_dir), "PYTHONPATH": str(PROJECT_ROOT)},
            )
            self.assertEqual(proc.returncode, 0, f"Step 06 public backbone run failed:\n{proc.stdout}\n{proc.stderr}")
            self.assertEqual(list(figs_dir.glob("*.pdf")), [])
            with open(out_dir / "genomic_clade_cohesion_summary.csv", encoding="utf-8") as fh:
                self.assertGreaterEqual(len(list(csv.DictReader(fh))), 4)
            with open(out_dir / "genomic_assignments.csv", encoding="utf-8") as fh:
                self.assertTrue(bool({r["genetic_sample_id"]: r for r in csv.DictReader(fh)}["PACTOMSCG1M"].get("nearest_tree_sister_taxon")))
            with open(out_dir / "introgressive_fbranch_summary.csv", encoding="utf-8") as fh:
                fb_rows = list(csv.DictReader(fh))
            self.assertTrue(len(fb_rows) > 0 and all(r["polarization_source"] == "public_nuclear_backbone" for r in fb_rows))
            for req_csv in ("public_backbone_concordance.csv", "public_organellar_placement.csv"):
                self.assertTrue((out_dir / req_csv).is_file() and (tables_dir / req_csv).is_file())

            with sqlite3.connect(str(db_path)) as conn_chk:
                gla_row = conn_chk.execute("SELECT public_backbone_clade, public_phytop_ils_index, public_phytop_ih_index FROM genetic_lineage_assignments WHERE run_id = ? AND genetic_sample_id = 'PACTOMSCG1M';", (run_id,)).fetchone()
                self.assertEqual(gla_row[0], "MO:Packera dubia+Packera schweinitziana")
                self.assertAlmostEqual(float(gla_row[1]), 0.21, places=4); self.assertAlmostEqual(float(gla_row[2]), 0.08, places=4)
                mv_row = conn_chk.execute("SELECT public_plastome_match, public_its_match, waxy_lineage_match, public_backbone_clade, public_phytop_ils_index, public_phytop_ih_index FROM v_integrative_triage_master WHERE run_id = ? AND catalogNumber = 'NCU_DUB_1';", (run_id,)).fetchone()
                self.assertEqual(mv_row[:4], ("Packera dubia", "Packera dubia", "Packera dubia", "MO:Packera dubia+Packera schweinitziana"))
                self.assertAlmostEqual(float(mv_row[4]), 0.21, places=4); self.assertAlmostEqual(float(mv_row[5]), 0.08, places=4)

    def test_backbone_colonless_astral_tips_and_partial_plastome_filter(self) -> None:
        from plantmatics.genomics.ingest.step06_rad_paraloss_homology import _backbone_tip_canons, _score_sample_against_refs
        with tempfile.TemporaryDirectory() as td:
            gd = Path(td)
            (gd / "public_nuclear_backbone").mkdir()
            (gd / "public_nuclear_backbone" / "public_packera_MO_Astral_lpp.tre").write_text("((Packera_dubia,Packera_aurea):1.5,Packera_obovata);\n", encoding="utf-8")
            tips = _backbone_tip_canons(gd)
            self.assertTrue({"packera dubia", "packera aurea", "packera obovata"}.issubset(tips))
            rng = np.random.default_rng(77)
            q_km = frozenset("".join(rng.choice(list("ACGT"), size=13).tolist()) for _ in range(120))
            full_ref = q_km | frozenset("".join(rng.choice(list("ACGT"), size=13).tolist()) for _ in range(85000))
            part_ref = frozenset(list(q_km)[:60]) | frozenset("".join(rng.choice(list("ACGT"), size=13).tolist()) for _ in range(500))
            q_str = "NNNN".join("".join(rng.choice(list("ACGT"), size=50).tolist()) for _ in range(4))
            # Verify partial <50k ref is excluded when >=80k complete plastome exists
            q_seq = "".join(rng.choice(list("ACGT"), size=200).tolist())
            km_q = frozenset(q_seq[i : i + 13] for i in range(len(q_seq) - 12))
            res = _score_sample_against_refs(("Packera dubia", "S1", q_seq, [("Packera cymbalaria", "packera cymbalaria", km_q), ("Packera aurea", "packera aurea", km_q | full_ref)], "plastome_13mer"))
            self.assertIsNotNone(res)
            self.assertEqual(res["nearest_backbone_sister"], "Packera aurea")

    def test_query_paraloss1272_nuclear_affinity_unpooled(self) -> None:
        import tarfile
        from plantmatics.genomics.ingest.step06_query_paraloss_affinity import QUERY_PARALOSS_AFFINITY_COLS, compute_query_paraloss_nuclear_affinity
        taxa = ("paupercula", "anonyma", "millefolium", "obovata", "aurea", "dubia", "schweinitziana")
        sids = ("PACPAUPAR1P", "PACMILVAL1P", "PACPAUVAL1M", "PACAURFK1P")
        alt, bseq = {"A": "G", "G": "A", "C": "T", "T": "C"}, "".join(np.random.default_rng(202612).choice(list("ACGT"), size=90).tolist())
        with tempfile.TemporaryDirectory() as td:
            gd, od = Path(td) / "genomics", Path(td) / "out"
            for d in (od, gd / "public_catalogs", gd / "snpsaurus_nextrad", gd / "public_nuclear_backbone"): d.mkdir(parents=True, exist_ok=True)
            (gd / "snpsaurus_nextrad" / "ref_packera.fasta").write_text(f">CTG1\n{bseq}\n", encoding="utf-8")
            (gd / "public_catalogs" / "public_packera_rad_paraloss_map.tsv").write_text("contig_id\tparaloss_locus\tparalogy_class\tlocus_paralogy_weight\taligned_bp\tidentity\tn_target_hits\tmapping_method\nCTG1\tLOC1\tsingle_copy\t1.50\t90\t0.9800\t1\tminimap2_sr\n", encoding="utf-8")
            fa_b = "".join(f">Packera_{t}\n{bseq[:2 + 4 * i] + alt[bseq[2 + 4 * i]] + bseq[3 + 4 * i:]}\n" for i, t in enumerate(taxa)).encode("utf-8")
            with tarfile.open(gd / "public_nuclear_backbone" / "public_packera_hybseq_loci.tar.gz", "w:gz") as tf:
                ti = tarfile.TarInfo("loci/LOC1.fasta"); ti.size = len(fa_b); tf.addfile(ti, io.BytesIO(fa_b))
            vcf_hdr = ["##fileformat=VCFv4.2", '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">', '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="DP">', '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="AD">', "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(sids)]
            vcf_body = [f"CTG1\t{p0 + 1}\tCTG1:{p0 + 1}\t{bseq[p0]}\t{alt[bseq[p0]]}\t99\tPASS\t.\tGT:DP:AD\t" + "\t".join("1/1:20:0,20" if j == si else "0/0:20:20,0" for j in range(4)) for si, p0 in ((0, 2), (1, 10), (3, 18), (2, 22))]
            (gd / "snpsaurus_nextrad" / "test.vcf").write_text("\n".join(vcf_hdr + vcf_body) + "\n", encoding="utf-8")
            p_csv = gd / "parsed_genomic_samples.csv"; p_csv.write_text("genetic_sample_id,replicate_pair_id,population_id,species_standardized,is_putative_novel_or_hybrid_query,geno_quality_pass\nPACPAUPAR1P,PACPAUPAR1,PAR,Packera paupercula,1,1\nPACMILVAL1P,PACMILVAL1,VAL_M,Packera millefolium,1,1\nPACPAUVAL1M,PACPAUVAL1,VAL_P,Packera paupercula,1,1\nPACAURFK1P,PACAURFK1,FK,Packera aurea,1,1\n", encoding="utf-8")
            ret = compute_query_paraloss_nuclear_affinity(gd, od, parsed_samples_csv=p_csv, max_workers=2)
            out_csv = od / "query_paraloss1272_nuclear_affinity.csv"; self.assertTrue(out_csv.is_file() and len(ret) == 4)
            rows = list(csv.DictReader(out_csv.read_text(encoding="utf-8").splitlines()))
            self.assertEqual((len(rows), {r["genetic_sample_id"] for r in rows}, set(rows[0].keys())), (4, set(sids), set(QUERY_PARALOSS_AFFINITY_COLS)))
            self.assertTrue(all(np.isfinite(float(r[c])) for r in rows for c in ("nearest_p_dist", "nearest_jc69_dist", *(f"dist_{t}" for t in taxa))))


if __name__ == "__main__":
    unittest.main()
