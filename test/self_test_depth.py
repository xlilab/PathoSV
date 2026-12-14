"""Exercise the normal depth wiring in both portable self-test input modes."""
import csv
import shutil

from src import sv_confidence

original_score = sv_confidence.score_vcf
TEST_ID = "PathoSVSelfTestDepth"


def score_with_depth_fixture(vcf, output, **kwargs):
    # The short-read fixture has small Manta calls. Add a synthetic large
    # candidate only at the confidence boundary to exercise the run's BAM.
    depth_vcf = output / "self_test_depth.vcf"
    shutil.copyfile(vcf, depth_vcf)
    with depth_vcf.open("a", encoding="utf-8") as handle:
        handle.write(f"chr1\t65000\t{TEST_ID}\tA\t<DEL>\t60\tPASS\tSVTYPE=DEL;END=165000"
                     "\tGT:GQ:PR:SR\t0/1:40:10,10:10,10\n")
    result = original_score(depth_vcf, output, **kwargs)
    with (output / sv_confidence.EVIDENCE).open() as handle:
        probe = next(row for row in csv.DictReader(handle, delimiter="\t") if row["caller_id"] == TEST_ID)
    if probe["depth_source"] != "bam_local" or not result["local_depth"]["unique_windows"]:
        raise RuntimeError("Portable self-test did not exercise automatic depth on the run BAM.")
    return result


def enable():
    sv_confidence.score_vcf = score_with_depth_fixture
