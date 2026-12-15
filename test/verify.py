"""Run a local FASTQ/BAM regression using synthetic reads on a GRCh38 slice."""
import json
import os
import shutil
import sys
from argparse import Namespace
from pathlib import Path

test_directory = Path(__file__).resolve().parent
sys.path.insert(0, str(test_directory.parent / "app"))
import pathosv
from self_test_depth import enable
enable()
from scope import verify as verify_scope
verify_scope(test_directory.parent / "app/clinical_knowledge.json.gz")

work = Path(sys.argv[1]).resolve()
work.mkdir()
fixture = test_directory / "fixture"
reference = work / "chr1.fa"
shutil.copyfile(fixture / reference.name, reference)
# The fixture has a short chromosome dictionary. Production CLI validation
# continues to require all primary GRCh38 chromosomes.
pathosv.PRIMARY = {"chr1": 2_000_000}
manifest = work / "reference.json"
pathosv.prepare_reference(Namespace(fasta=reference, output=manifest, reuse_indices=False, bam_only=False))
params = dict(sample="Synthetic01", reference=manifest, tissue="Retina", threads=4, memory_gb=8)
fastq = work / "from_fastq"
bam = work / "from_bam"
pathosv.run(Namespace(
    bam=None, reads=[fixture / "reads_1.fq.gz", fixture / "reads_2.fq.gz"], output=fastq, **params
))
pathosv.run(Namespace(bam=fastq / "alignment.bam", reads=None, output=bam, **params))
for name in ("locus_review.tsv","core_del_review.tsv","coding_review.tsv","rd_segments.tsv","rd_controls.tsv","rd_calibration.tsv","dual_windows.tsv","integrated_candidates.tsv","recurrent_review.tsv","sv_burden_audit.tsv","sv_burden_focus.tsv","adaptive_windows.tsv","clinical_recheck.tsv","eligible_sv.tsv", "pathosv_Retina_transcriptom_annotation.txt",
             "candidate_svs.tsv", "candidate_sv_genes.tsv", "prioritized_candidates.tsv",
             "sv_technical_evidence.tsv", "sv_depth_windows.tsv", "candidate_sv_review.tsv", "clinical_sv_review.tsv", "syndrome_review.tsv", "syndrome_protected.tsv", "syndrome_pending.tsv", "syndrome_audit.tsv"):
    if (fastq / name).read_bytes() != (bam / name).read_bytes():
        raise RuntimeError(f"FASTQ and BAM outputs differ for {name}.")
for result in (fastq, bam):
    status = json.loads((result / "run.json").read_text())
    if status["status"] != "complete" or status["counts"]["eligible"] < 4:
        raise RuntimeError(f"Unexpected fixture result: {status}")
    if status["source_revision"] != os.environ["PATHOSV_REVISION"]:
        raise RuntimeError(f"Unrecognized source revision: {status['source_revision']}")
    if not (result / "PathoSV_report.html").is_file():
        raise RuntimeError(f"Missing review report: {result}")
    review = status["clinical_review"]
    page = (result / "PathoSV_clinical_review.html").read_text(encoding="utf-8")
    digest = (test_directory.parent / "app/clinical_knowledge.sha256").read_text().split()[0]
    if (status["outputs"]["report"] != "PathoSV_clinical_review.html"
            or review["knowledge"]["sha256"] != digest
            or review["knowledge"]["version"] not in page
            or review["coverage"]["state"] != "no_context"
            or review["coverage"]["matched_genes"] != 0
            or review["conclusion"] not in page or "无法作患者特异判断" not in review["conclusion"]):
        raise RuntimeError(f"Clinical review self-test failed: {result}")
print(f"PASS: both input modes completed and twenty-six result tables are identical. Reports: {work}")
from src import recurrence
import sqlite3,hashlib
assert not recurrence.EXTENDED
assert list((test_directory.parent/'app').rglob('*.sqlite'))==[recurrence.DEFAULT]
meta=json.loads(recurrence.DEFAULT.with_suffix('.json').read_text())
assert meta['sha256']==recurrence.SHA==hashlib.sha256(recurrence.DEFAULT.read_bytes()).hexdigest()
assert meta['version']==recurrence.VERSION
con=sqlite3.connect(recurrence.DEFAULT.resolve().as_uri()+'?mode=ro&immutable=1',uri=True)
assert set(con.execute("select name from sqlite_schema where type='table'"))=={('counts',),('excess',)}
for table,fields,size in [('counts','ch k a z kg','intervals'),('excess','ch k xmax ymin end_floor start_cap lmin lmax kg','query_regions')]:
    assert [v[1] for v in con.execute('pragma table_info('+table+')')]==fields.split()
    assert con.execute('select count(*) from '+table).fetchone()[0]==meta[size]
con.close()
print('PASS aggregate recurrence schema, counts and checksum')

import csv
for root in (fastq,bam):
    with (root/'sv_burden_audit.tsv').open() as f:
        assert all(not row['raw_gtex'] for row in csv.DictReader(f,delimiter='\t'))
    page=(root/'PathoSV_clinical_review.html').read_text()
    assert 'GTEx 原始复现未评估' in page
print('PASS missing cohort is explicitly unassessed')

for root in (fastq, bam):
    page=(root/'PathoSV_clinical_review.html').read_text()
    state=json.loads((root/'run.json').read_text())
    assert '<main id="review091">' in page and 'id="full"' in page
    assert state["report_visuals"]["primary"] == 0
    assert "本次无主表候选" in page
print("PASS integrated review summary and complete original detail")
