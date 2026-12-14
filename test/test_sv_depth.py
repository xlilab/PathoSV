import csv
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

from src.sv_confidence import DEPTH_WINDOWS, EVIDENCE, opposing_cnvs, score_vcf
from src.sv_depth import evaluate, window_sets


class LocalDepthTests(unittest.TestCase):
    def test_low_flanks_and_variable_event_depth_are_flagged(self):
        groups = window_sets("chr1", 100_000, 200_000, 400_000, None)
        left, center, right = groups
        coverage = dict.fromkeys(left + right, 20)
        coverage.update(zip(center, [10] * 5 + [20] * 4))
        self.assertEqual(evaluate(groups, coverage, "DEL"), (0.5, "variable_event_depth"))
        coverage.update(dict.fromkeys(left, 5))
        self.assertEqual(evaluate(groups, coverage, "DEL"), (None, "low_flank_depth"))

    def test_opposite_types_require_reciprocal_overlap(self):
        calls = {"a": ("chr1", 100, 200, "DEL"), "b": ("chr1", 110, 210, "DUP"),
                 "c": ("chr1", 105, 400, "DUP")}
        self.assertEqual(opposing_cnvs(calls), {"a": ["b"], "b": ["a"]})

    @unittest.skipUnless(shutil.which("samtools"), "requires packaged samtools")
    def test_real_indexed_bam_automatic_depth_and_explicit_override(self):
        samtools = shutil.which("samtools")
        lengths = {"chr1": 15_000_000}
        events = ((100_000, 200_000, "DEL", "supported", 10),
                  (400_000, 500_000, "DUP", "duplication", 30),
                  (1_000_000, 12_000_000, "DEL", "neutral", 20),
                  (13_000_000, 13_100_000, "DEL", "unassessed", 10))
        with tempfile.TemporaryDirectory() as directory:
            work = Path(directory)
            sam, bam, vcf = (work / name for name in ("fixture.sam", "fixture.bam", "fixture.vcf"))
            regions = {}
            for start, end, _, ident, copies in events:
                for side, windows in enumerate(window_sets("chr1", start, end, lengths["chr1"], None)):
                    for _, left, right in windows:
                        regions[left, right] = copies if side == 1 else 0 if ident == "unassessed" else 20
            with sam.open("w") as handle:
                handle.write("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:400000\n")
                for (left, right), copies in sorted(regions.items()):
                    for pos in range(left + 1, right + 1, 100):
                        for copy in range(copies):
                            handle.write(f"read{left}_{pos}_{copy}\t0\tchr1\t{pos}\t60\t100M\t*\t0\t0\t"
                                         + "A" * 100 + "\t" + "I" * 100 + "\n")
            subprocess.run([samtools, "sort", "-o", bam, sam], check=True, capture_output=True)
            subprocess.run([samtools, "index", bam], check=True, capture_output=True)
            with vcf.open("w") as handle:
                handle.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTEST\n")
                for start, end, kind, ident, _ in events:
                    handle.write(f"chr1\t{start}\t{ident}\tA\t<{kind}>\t60\tPASS\tSVTYPE={kind};END={end}"
                                 "\tGT:GQ:PR:SR\t0/1:40:10,10:10,10\n")
            for external in (None, work / "external.tsv"):
                if external:
                    external.write_text("caller_id\tnormalized_depth_ratio\nsupported\t1.02\n")
                summary = score_vcf(vcf, work, alignment=bam, samtools=samtools, lengths=lengths,
                                    depth_tsv=external)
                with (work / EVIDENCE).open() as handle:
                    rows = {row["caller_id"]: row for row in csv.DictReader(handle, delimiter="\t")}
                self.assertEqual(rows["supported"]["technical_tier"], "exploratory" if external else "high_confidence")
                self.assertEqual(rows["supported"]["normalized_depth_ratio"], "1.02" if external else "0.5")
                self.assertEqual(rows["supported"]["depth_source"], "external_tsv" if external else "bam_local")
                self.assertEqual(rows["neutral"]["depth_evidence"], "discordant")
                self.assertEqual(rows["neutral"]["technical_tier"], "exploratory")
                self.assertEqual(rows["duplication"]["normalized_depth_ratio"], "1.5")
                self.assertEqual(rows["duplication"]["depth_evidence"], "supports")
                self.assertEqual(rows["unassessed"]["depth_qc"], "low_flank_depth")
                self.assertEqual(rows["supported"]["local_depth_evidence"], "supports")
                self.assertEqual(rows["supported"]["depth_qc"], "conflicting_sources" if external else "measured")
                self.assertEqual(summary["local_depth"]["targeted"], 4)
                with (work / DEPTH_WINDOWS).open() as handle:
                    windows = list(csv.DictReader(handle, delimiter="\t"))
                self.assertEqual(sum(w["caller_id"] == "neutral" and w["region"] == "interior"
                                     for w in windows), 39)

if __name__ == "__main__":
    unittest.main()
