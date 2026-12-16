"""Use after verify.py, in its isolated synthetic workspace."""
import sys, json, csv
from pathlib import Path
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent/'app'))
import pathosv
from self_test_depth import enable
enable()
pathosv.PRIMARY={"chr1":2000000}
work=Path(sys.argv[1]).resolve()
for mode,args in [('auto_fastq',['--reads',str(root/'fixture/reads_1.fq.gz'),str(root/'fixture/reads_2.fq.gz')]),
                  ('auto_bam',['--bam',str(work/'from_fastq/alignment.bam')])]:
    out=work/mode
    sys.argv=['pathosv','run','--reference',str(work/'reference.json'),'--sample','Synthetic01','--output',str(out),
              '--threads','4','--memory-gb','8',*args]
    pathosv.main()
    state=json.loads((out/'run.json').read_text())
    assert state['status']=='complete' and state['tissue']=='AUTO'
    assert state['report_visuals']['primary']==0 and state['reverse']['profiles']>=1
    page=(out/'PathoSV_clinical_review.html').read_text()
    assert 'id="reverse"' in page and 'ATAD3A' in page
    assert len(list(csv.DictReader((out/'reverse_tissues.tsv').open(),delimiter='\t')))==55*state['reverse']['profiles']
    for name in ['eligible_sv.tsv','pathosv_background_af_annotation.txt','sv_technical_evidence.tsv']:
        assert (out/name).read_bytes()==(work/'from_fastq'/name).read_bytes(),name
for name in ['reverse_diseases.tsv','reverse_tissues.tsv','clinical_sv_review.tsv','integrated_candidates.tsv']:
    assert (work/'auto_fastq'/name).read_bytes()==(work/'auto_bam'/name).read_bytes(),name
print('PASS AUTO CLI, paired FASTQ/BAM, 55-tissue ranking, unchanged SV/AF and clinical safeguards')
for name in ('from_fastq','from_bam','auto_fastq','auto_bam'):
    d=work/name
    state=json.loads((d/'run.json').read_text())
    page=(d/'PathoSV_clinical_review.html').read_text()
    with (d/'research_top3.tsv').open() as stream:
        leads=list(csv.DictReader(stream,delimiter='\t'))
    assert 0 < len(leads) == state['reverse']['research_count'] <= 3
    assert leads[0]['SYMBOL']=='ATAD3A' and leads[0]['research_rank']=='1'
    assert state['report_visuals']['primary']==0
    assert 'data-gene="ATAD3A"' in page and page.count('id="lead1"')==1
    assert '科研探索 Top 3' in page and 'research_top3.tsv' in page
for a,b in [('auto_fastq','auto_bam'),('from_fastq','from_bam')]:
    assert (work/a/'research_top3.tsv').read_bytes()==(work/b/'research_top3.tsv').read_bytes()
print('PASS research ranks, reports and parallel evidence tiers')
