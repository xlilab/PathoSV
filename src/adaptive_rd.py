"""Supplemental local RD for targeted autosomal CNVs. No tier changes."""
from time import monotonic
from bisect import bisect_right
from . import sv_depth as rd
from .sv_results import write_tsv
from .clinical_triage import eligible_key,technical_key
from .sv_results import read_rows

def windows(ch,a,z,length,mask):
    n=z-a
    if n>=100000:return rd.window_sets(ch,a,z,length,mask)
    count,width,gap=(3,max(50,n//5),max(100,n//4)) if n<1000 else (
        (5,min(500,n//7),min(1000,n//3)) if n<10000 else (7,min(2000,n//10),min(5000,n//4)))
    margin=min(gap,(n-count*width)//2)
    def sample(lo,hi,k):
        if hi-lo<k*width:return []
        result=[]
        starts,ends=mask.get(ch,((),())) if mask else ((),())
        for j in range(k):
            x=lo+(hi-lo-width)*j//(k-1)
            idx=bisect_right(ends,x)
            if x>=0 and x+width<=length and (idx==len(starts) or starts[idx]>=x+width):
                result.append((ch,x,x+width))
        return result
    return sample(a-gap-7*width,a-gap,5),sample(a+margin,z-margin,count),sample(z+gap,z+gap+7*width,5)

def targets(paths,protected):
    pc=set();high=set();whole=set()
    for f in paths:
        for r in read_rows(f):
            if r['GENE_TYPE']!='protein_coding' or r['Consequence'] not in ('Overlap exon','Overlap all gene'):continue
            k=eligible_key(r);pc.add(k)
            if r['Consequence']=='Overlap all gene':whole.add(k)
            if r.get('TDR_raw') not in (None,'','-') and 0.25<float(r['TDR_raw'])<=1:high.add(k)
    return pc,high,whole,pc|{eligible_key(r) for r in read_rows(protected)}

def measure(out,keys,records,bam,sam,lengths,mask=None,large=False):
    tic=monotonic()
    planned={}; result={}
    for k in sorted(keys):
        ch,a,z,kind,_=k
        if kind not in ('DEL','DUP'):continue
        n=z-a
        if n>=100000 and not large:continue
        r=records.get(k,{})
        if n<200:why='under_200_read_evidence_only'
        elif ch.removeprefix('chr') not in rd.AUTOSOMES:why='nonautosomal'
        elif r.get('sample_filter') not in ('PASS','.','') or r.get('filter')!='PASS':why='filter'
        elif r.get('gt','').replace('|','/') not in ('0/1','1/0','1/1'):why='unresolved_ploidy'
        elif not bam:why='no_alignment'
        elif ch not in lengths or z>lengths[ch]:why='contig_unavailable'
        else:
            groups=windows(ch,a,z,lengths[ch],mask)
            required=rd.interior_window_count(n) if n>=100000 else 3 if n<1000 else 5 if n<10000 else 7
            if min(len(groups[0]),len(groups[2]))>=3 and len(groups[1])>=(2*required+2)//3:
                planned[k]=groups
                continue
            why='insufficient_windows'
        result[k]=('',why,'not_assessed')
    coverage=rd.measure_windows(bam,sam,planned)
    for k,groups in planned.items():
        ratio,qc=rd.evaluate(groups,coverage,k[3])
        result[k]=(ratio if ratio is not None else '',qc,rd.depth_category(k[3],ratio) if qc=='measured' else 'not_assessed')
    write_tsv(out/'adaptive_windows.tsv','id region chrom start end coverage'.split(),
              (dict(id=k[4],region=region,chrom=w[0],start=w[1],end=w[2],coverage=coverage[w])
               for k,groups in planned.items() for region,group in zip(('left','inside','right'),groups) for w in group))
    return result,dict(windows=len(coverage),seconds=round(monotonic()-tic,3),targeted=len(result),sampled=len(planned))
