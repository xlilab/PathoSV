"""Versioned GIAB context, independent of clinical labels and AF."""
import hashlib,json,zlib,random
from pathlib import Path
from bisect import bisect_right,bisect_left
from functools import lru_cache
from statistics import median
import numpy as np
from . import rd_sample
from .core_review import ploidy_region
from .sv_depth import AUTOSOMES

BASE=Path(__file__).with_name('giab33.bin')
META=json.loads(BASE.with_suffix('.json').read_text())
@lru_cache(maxsize=1)
def verify():
    with BASE.open('rb') as f:
        if hashlib.file_digest(f,'sha256').hexdigest()!=META['sha256']:
            raise ValueError('GIAB GRCh38 stratification digest mismatch')
    return True

@lru_cache(maxsize=128)
def bounds(c,label):
    verify()
    offset,n,size=META['blocks'][c+'/'+label]
    with BASE.open('rb') as f:
        f.seek(offset)
        a=np.frombuffer(zlib.decompress(f.read(n)),dtype='<u4')
    if len(a)!=size:raise ValueError('GIAB index truncated')
    return memoryview(np.cumsum(a,dtype=np.uint32))

def overlap(v,a,z):
    if z<=a:return 0
    i=bisect_right(v,a);j=bisect_left(v,z)
    if i==j:return z-a if i%2 else 0
    left=v[i]-a if i%2 else 0
    right=z-v[j-1] if j%2 else 0
    x=i+i%2;y=j-j%2
    if y-x>100:
        m=np.asarray(v)[x:y]
        return left+right+int((m[1::2]-m[::2]).sum())
    return left+right+sum(v[k+1]-v[k] for k in range(x,y,2))

def context(k):
    c,a,z,t,_=k
    if c+'/union' not in META['blocks']:return 'not_assessed','', ''
    # Evaluate both bases adjacent to each breakpoint. INS has only one anchor.
    pts=[a] if t=='INS' else [a,z]
    tags=[g for g in ('SD','lowmap','repeat','other','union')
          if any(overlap(bounds(c,g),x-1,x+1) for x in pts)]
    if any(not rd_sample.clear(gap_index(),c,x-1,x+1) for x in pts):tags.append('gap')
    ratio=round(overlap(bounds(c,'union'),a,z)/(z-a),6) if z>a and t in ('DEL','DUP') else ''
    return ('difficult' if tags else 'outside_mask'),','.join(tags),ratio

@lru_cache(maxsize=1)
def gap_index():
    from .sv_confidence import read_mask
    return read_mask(BASE.with_name('gaps38.bed'))

def ploidy_plan(lengths):
    rng=random.Random(20261214);out={}
    for name,n in [('auto',96),('chrX',80),('chrY',48)]:
        choices=sorted(c for c in lengths if c.removeprefix('chr') in AUTOSOMES) if name=='auto' else [name]
        if not choices or any(c not in lengths or lengths[c]<1000000 for c in choices):continue
        bins=set()
        for j in range(25000):
            c=rng.choice(choices);a=rng.randrange(100000,lengths[c]-100000);z=a+500
            if (c,a//50000) in bins or not rd_sample.clear(gap_index(),c,a,z):continue
            if name!='auto' and not ploidy_region(c,a,z,'DEL').endswith('_nonPAR'):continue
            if any(overlap(bounds(c,g),a,z) for g in ('lowmap','SD','other')):continue
            if overlap(bounds(c,'union'),a,z)>100:continue
            bins.add((c,a//50000));out[c,a,z]=name
            if len(bins)==n:break
    return out

def fit_ploidy(groups):
    summary={'model':'unresolved','scope':'nonPAR_depth_proxy','n':{k:len(v) for k,v in groups.items()}}
    if any(len(groups.get(k,[]))<n for k,n in [('auto',60),('chrX',40),('chrY',20)]):return summary
    a,x,y=[median(groups[k]) for k in ('auto','chrX','chrY')]
    if a<10 or rd_sample.mad(groups['auto'])>.3*a:return summary
    x,y=x/a,y/a
    summary.update(x_ratio=round(x,4),y_ratio=round(y,4),autosome=round(a,3))
    if any(rd_sample.mad(groups[k])>.25*a for k in ('chrX','chrY')):return summary
    if .32<=x<=.68 and .25<=y<=.75:summary['model']='X1Y1_like'
    elif .75<=x<=1.25 and y<=.08:summary['model']='X2Y0_like'
    return summary

def sample_model(bam,sam,lengths,mask=None,strip=False):
    if not bam:return {'model':'unresolved','scope':'no_alignment'}
    windows=ploidy_plan(lengths)
    windows={w:g for w,g in windows.items() if rd_sample.clear(mask or {},*w)}
    ref=lambda w:(w[0].removeprefix('chr'),*w[1:]) if strip else w
    vals=rd_sample.paired(bam,sam,[ref(w) for w in windows])
    groups={'auto':[],'chrX':[],'chrY':[]}
    for w,g in windows.items():groups[g].append(vals[ref(w)][1])
    return fit_ploidy(groups)

def expected(k,model):
    p=ploidy_region(*k[:4])
    if p=='autosome':return '2'
    if not p.endswith('_nonPAR'):return 'PAR_review' if 'PAR' in p else 'unresolved'
    if model=='X1Y1_like':return '1'
    if model=='X2Y0_like':return '2' if p.startswith('X') else 'absent_review'
    return 'unresolved'

def sex_depth(bam,sam,lengths,mask,keys,strip=False):
    """Local non-PAR ratios only. Do not translate diploid GT into haploid calls."""
    from .adaptive_rd import windows
    if not bam:return {}
    plans={}
    for k in keys:
        c,a,z,t,i=k
        if c not in ('chrX','chrY') or t not in ('DEL','DUP') or not 200<=z-a<100000 or c not in lengths:continue
        if not ploidy_region(c,a,z,t).endswith('_nonPAR'):continue
        groups=windows(c,a,z,lengths[c],mask)
        groups=[[w for w in group if ploidy_region(*w,t).endswith('_nonPAR') and
                 rd_sample.clear(gap_index(),*w) and not any(overlap(bounds(c,m),*w[1:]) for m in ('lowmap','SD'))] for group in groups]
        if all(len(g)>=3 for g in groups):plans[k]=groups
    ref=lambda w:(w[0].removeprefix('chr'),*w[1:]) if strip else w
    vals=rd_sample.paired(bam,sam,list({ref(w) for v in plans.values() for g in v for w in g}))
    out={}
    for k,gs in plans.items():
        ratios=[];good=True
        for q in (0,1):
            a,b,z=[median(vals[ref(w)][q] for w in g) for g in gs]
            if min(a,z)<10 or max(a,z)>1.5*min(a,z):good=False
            ratios.append(round(2*b/(a+z),5) if a+z else '')
        out[k]=(*ratios,'descriptive' if good else 'unreliable')
    return out

def gate(r,region,joint,scope):
    if r['dual_class']=='discordant' or r['rd_state'] in ('conflict','discordant') or r['genotype_fit'] in ('mismatch','boundary'):
        return 'conflict'
    if region!='outside_mask' or r['mask']=='masked':return 'difficult_region'
    if scope!='reference_gaps' or r['mask']!='clear':return 'mask_pending'
    if joint!='concordant':return joint
    if r['hold'] or r['focus']!='low_AF' or not r['strict_af'] or not r['af_A'] or r['af_conflict']=='1':return 'frequency_pending'
    return 'supported'

def review(out,ctx):
    from .core_review import background,depth_band,key,support
    from .sv_results import read_rows,write_tsv
    profile=ctx.get('_ploidy',{'model':'unresolved','scope':'not_measured'})
    source=ctx.get('_gap_scope','legacy_or_unknown')
    ratios=ctx.get('_sex_rd',{})
    groups=background(out);index={};rows=[]
    header='CHROM START END SVTYPE Call_ID difficulty hit_classes difficult_fraction mask_source local_mask joint case_evidence ploidy_region model baseline_CN nonpar_q0 nonpar_q20 nonpar_qc background_callable_n'.split()
    for r in read_rows(out/'sv_burden_audit.tsv'):
        k=key(r);c,a,z,t,i=k
        area,tags,fraction=context(k)
        joint=support(r,depth_band(r,groups)[-1])[0]
        state=gate(r,area,joint,source) if t in ('DEL','DUP') else 'junction_only'
        CN=expected(k,profile['model'])
        values=(*k,area,tags,fraction,source,r['mask'],joint,state,ploidy_region(*k[:4]),profile['model'],CN,
                *ratios.get(k,('','','not_measured')),'unknown')
        row=dict(zip(header,values,strict=True))
        rows.append(row);index[k]=row
    write_tsv(out/'locus_review.tsv',header,rows)
    ctx['_loci']=index
    ctx['_locus_stats']=dict(profile=profile,mask=META['version'],sha256=META['sha256'],supplement=source,
                             events=len(rows),scope='event_local_evidence_only',background_callable_n='unknown')
