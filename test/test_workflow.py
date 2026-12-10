import csv
import gzip
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import pathosv
from src.sv_results import EVENTS, GENES, REPORT, normalize_tdr, read_rows, write_review_outputs


class WorkflowTests(unittest.TestCase):
    def setUp(self):
        work = tempfile.TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.work = Path(work.name)
        self.references = {
            key: pathosv.ROOT / "ref_dir" / file
            for key, file in pathosv.REFERENCES.items()
        }

    def report_status(self):
        return {
            "sample_alias": "Test01", "assembly": "GRCh38", "tissue": "Retina", "input_type": "BAM",
            "release": "test", "source_revision": "fixture", "maintainer": pathosv.MAINTAINER,
            "development_initiator": "Xin Li", "paper": pathosv.DOI, "repository": pathosv.REPOSITORY,
        }

    def test_vcf_filters_and_normalizes(self):
        header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTEST\n"
        vcf = self.work / "sample.vcf.gz"
        with gzip.open(vcf, "wt") as handle:
            handle.write(header)
            handle.write(
                "chr1\t101\tdel\tA\t<DEL>\t.\tPASS\tEND=251;SVTYPE=DEL\tGT\t0/1\n"
                "chr1\t101\tdup_id\tA\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=251\tGT\t0/1\n"
                "chr1\t500\tins\tA\t<INS>\t.\tPASS\tSVTYPE=INS;SVLEN=80\tGT\t1|0\n"
                "chr1\t500\tshort\tA\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=520\tGT\t0/1\n"
                "chr1\t600\tfiltered\tA\t<DUP>\t.\tLowQual\tSVTYPE=DUP;END=680\tGT\t0/1\n"
                "chr1\t800\tnoGT\tA\t<DUP>\t.\tPASS\tSVTYPE=DUP;END=880\tGT\t1/.\n"
                "chr1\t901\tbnd\tA\t]chr2:901]A\t.\tPASS\tSVTYPE=BND\tGT\t0/1\n"
            )
        table = self.work / "eligible.tsv"
        counts = pathosv.eligible_calls(vcf, table, {"chr1": 1000})
        self.assertEqual(counts, {
            "records_after_inversion_conversion": 7, "eligible": 2, "duplicate_interval": 1,
            "below_50bp": 1, "caller_filter": 1, "no_alternate_genotype": 1,
            "unsupported_type_contig_or_alleles": 1,
        })
        self.assertEqual(table.read_text().splitlines()[1:], ["chr1\t101\t251\tDEL\tdel", "chr1\t500\t580\tINS\tins"])

    def test_missing_reference_argument_explains_how_to_prepare_it(self):
        result = subprocess.run(
            [sys.executable, str(pathosv.ROOT / "pathosv.py"), "run", "--bam", "sample.bam",
             "--sample", "S01", "--tissue", "Retina", "--output", str(self.work / "result")],
            capture_output=True, text=True,
        )
        self.assertEqual(result.returncode, 2)
        self.assertIn("prepare-reference --fasta", result.stderr)
        self.assertIn("same FASTA used for alignment", result.stderr)
        self.assertFalse((self.work / "result").exists())

    def test_passing_fasta_as_reference_records_actionable_preflight_failure(self):
        fasta = self.work / "GRCh38.fa"
        fasta.write_text(">chr1\nACGT\n")
        result = subprocess.run(
            [sys.executable, str(pathosv.ROOT / "pathosv.py"), "run", "--bam", "sample.bam",
             "--sample", "S01", "--tissue", "Retina", "--output", str(self.work / "result"),
             "--reference", str(fasta)],
            capture_output=True, text=True,
        )
        self.assertEqual(result.returncode, 1)
        self.assertIn("--reference expects a JSON manifest", result.stderr)
        self.assertIn("prepare-reference --fasta", result.stderr)
        status = json.loads((self.work / "result" / "run.json").read_text())
        self.assertEqual(status["status"], "failed")
        self.assertEqual(status["stage"], "preflight")

    def test_bam_only_manifest_reports_how_to_enable_fastq(self):
        fasta = self.work / "test.fa"
        fasta.write_text(">chr1\nACGT\n")
        index = self.work / "test.fa.fai"
        index.write_text("chr1\t4\t6\t4\t5\n")
        manifest = self.work / "reference.json"
        manifest.write_text(json.dumps({
            "format": 1, "assembly": "GRCh38", "fasta": fasta.name, "contig_md5": {},
            "input_modes": ["BAM"],
            "sha256": {part.name: pathosv.sha256(part) for part in (fasta, index)},
        }))
        with patch.object(pathosv, "PRIMARY", {"chr1": 4}):
            self.assertEqual(pathosv.load_reference(manifest, needs_bwa=False)[0], fasta)
            with self.assertRaisesRegex(ValueError, "without --bam-only"):
                pathosv.load_reference(manifest, needs_bwa=True)

    def test_annotation_error_lists_all_missing_files_and_setting(self):
        with patch.dict(pathosv.os.environ, {"PATHOSV_ANNOTATION_DIR": str(self.work)}):
            with self.assertRaises(ValueError) as raised:
                pathosv.annotation_paths()
        message = str(raised.exception)
        self.assertIn("PATHOSV_ANNOTATION_DIR", message)
        for filename in pathosv.REFERENCES.values():
            self.assertIn(filename, message)

    def test_empty_annotation_has_valid_header_and_no_candidates(self):
        table = self.work / "eligible.tsv"
        table.write_text("CHROM\tSTART\tEND\tSVTYPE\tCall_ID\n")
        counts = pathosv.annotate(
            table, "Brain-Cerebellum", self.work, self.work / "log", self.references, True
        )
        self.assertEqual(counts, (0, 0))
        self.assertIn("TDR", (self.work / "prioritized_candidates.tsv").read_text().splitlines()[0])
        status = dict(self.report_status(), tissue="Brain-Cerebellum")
        annotated = self.work / "pathosv_Brain-Cerebellum_transcriptom_annotation.txt"
        result = write_review_outputs(self.work, annotated, status, {"eligible": 0, "rare": 0})
        self.assertEqual(result["tdr_prioritized_svs"], 0)
        self.assertEqual(list(read_rows(self.work / EVENTS)), [])
        self.assertIn("没有达到本次筛选条件的候选 SV", (self.work / REPORT).read_text())

    def test_annotation_reference_rejects_modified_snapshot(self):
        checksums = pathosv.validate_annotation_assets(self.references)
        self.assertEqual(set(checksums), set(pathosv.REFERENCES.values()))
        replacement = self.work / self.references["background"].name
        replacement.write_bytes(self.references["background"].read_bytes() + b"changed")
        with self.assertRaisesRegex(ValueError, "Annotation checksum mismatch"):
            pathosv.validate_annotation_assets(dict(self.references, background=replacement))

    def test_annotation_boundary_and_conflicting_clinvar(self):
        contents = {
            "background": (
                "CHROM\tSTART\tEND\tSVTYPE\tBackground_AF\n"
                "chr1\t130\t230\tDEL\t0.001\nchr1\t140\t230\tDEL\t0.005\n"
                "chr1\t150\t230\tDEL\t0.5\n"
            ),
            "gene": (
                "CHROM\tSTART\tEND\tENSG\tGENE_TYPE\tSYMBOL\tMIM\tPhenotypes\tGO_MF\tGO_BP\tGO_CC\n"
                "chr1\t100\t400\tG1\tprotein_coding\tG1\t-\t-\t-\t-\t-\n"
                "chr1\t500\t900\tG2\tprotein_coding\tG2\t-\t-\t-\t-\t-\n"
            ),
            "exon": (
                "CHROM\tSTART\tEND\tENSG\tENST\tCLASS\tTRANS_TYPE\tMANE\n"
                "chr1\t150\t200\tG1\tT1\texon\tprotein_coding\tMANE\n"
                "chr1\t270\t320\tG1\tT2\texon\tprotein_coding\tOTHER\n"
                "chr1\t550\t600\tG2\tT3\texon\tprotein_coding\tMANE\n"
                "chr1\t770\t820\tG2\tT4\texon\tprotein_coding\tOTHER\n"
            ),
            "gnocchi": "chrom\tstart\tend\tz\nchr1\t100\t200\t2.0\nchr1\t230\t300\t3.0\n",
            "tpm_trans": "ENST\tENSG\tRetina\nT1\tG1\t0.254\nT2\tG1\t0.746\nT3\tG2\t0.25\nT4\tG2\t0.75\n",
        }
        refs = {key: self.work / f"{key}.tsv" for key in (*contents, "clinvar")}
        for key, value in contents.items():
            refs[key].write_text(value)
        eligible = self.work / "eligible.tsv"
        eligible.write_text("CHROM\tSTART\tEND\tSVTYPE\nchr1\t130\t230\tDEL\nchr1\t530\t630\tDEL\n")
        clinvar = ["chr1\t130\t230\tDeletion\tPathogenic\tA\t2\n", "chr1\t130\t230\tDeletion\tBenign\tB\t1\n"]
        outputs = []
        for rows in (clinvar, list(reversed(clinvar))):
            refs["clinvar"].write_text("CHROM\tSTART\tEND\tSVTYPE\tCLNSIG\tCLNDN\tALLELEID\n" + "".join(rows))
            self.assertEqual(pathosv.annotate(eligible, "Retina", self.work, self.work / "log", refs, False), (2, 1))
            outputs.append((self.work / "prioritized_candidates.tsv").read_text())
        self.assertEqual(outputs[0], outputs[1])
        (candidate,) = csv.DictReader(outputs[0].splitlines(), delimiter="\t")
        self.assertEqual(candidate["TDR"], "0.25")
        self.assertAlmostEqual(float(candidate["TDR_raw"]), 0.254)
        self.assertEqual(float(candidate["Background_AF"]), 0.005)
        self.assertEqual(float(candidate["Gnocchi"]), 3.0)
        self.assertEqual(candidate["ClinVar_match_status"], "disagreeing_labels")
        self.assertEqual(candidate["ClinVar_CLNSIG"], "Conflicting matches")
        self.assertEqual([row["ALLELEID"] for row in json.loads(candidate["ClinVar_matches"])], ["1", "2"])

        priority = self.work / "prioritized_candidates.tsv"
        lines = priority.read_text().splitlines(keepends=True)
        priority.write_text("".join([*lines, lines[1]]))
        annotated = self.work / "pathosv_Retina_transcriptom_annotation.txt"
        annotated.write_text(annotated.read_text().replace("\t0.25\t0.254\t", "\t0.25\t1.1\t"))
        status = dict(self.report_status(), maintainer="<test>")
        result = write_review_outputs(self.work, annotated, status, {"eligible": 2, "rare": 2})
        self.assertEqual(result["tdr_prioritized_source_rows"], 2)
        self.assertEqual(result["tdr_prioritized_sv_gene_pairs"], 1)
        self.assertEqual(result["tdr_out_of_range_sv_gene_pairs"], 1)
        (event,) = read_rows(self.work / EVENTS)
        (gene,) = read_rows(self.work / GENES)
        self.assertEqual(event["background_match_status"], "matched")
        self.assertEqual(event["background_match_count"], "2")
        self.assertEqual(gene["source_row_count"], "2")
        self.assertIn("&lt;test&gt;", (self.work / REPORT).read_text())
        self.assertEqual(normalize_tdr(1.0000000000000004), 1.0)
        self.assertEqual(normalize_tdr(1.1), 1.1)

    def test_historical_retina_tdr(self):
        table = self.work / "eligible.tsv"
        table.write_text(
            "CHROM\tSTART\tEND\tSVTYPE\nchr1\t1510714\t1516932\tDUP\n"
            "chr1\t6474060\t6474152\tDEL\nchr20\t25313454\t25555587\tINV\n"
        )
        counts = pathosv.annotate(table, "Retina", self.work, self.work / "log", self.references, False)
        self.assertEqual(counts, (3, 6))

        def key(row):
            return row["IND"], row["ENSG"], row["Consequence"]

        with (pathosv.ROOT / "test/test_sv_Retina_transcriptom_annotation.txt").open() as handle:
            expected = {key(row): float(row["TDR"]) for row in csv.DictReader(handle, delimiter="\t")
                        if row["TDR"] not in {"", "-"}}
        with (self.work / "prioritized_candidates.tsv").open() as handle:
            seen = {key(row): float(row["TDR"]) for row in csv.DictReader(handle, delimiter="\t")}
        self.assertEqual(len(seen), 6)
        self.assertEqual(seen, {record: expected[record] for record in seen})


if __name__ == "__main__":
    unittest.main()
