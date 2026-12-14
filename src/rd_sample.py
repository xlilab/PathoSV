"""Reproducible matched control windows and targeted disjoint CNV segments."""
from collections import defaultdict
from bisect import bisect_left,bisect_right
import random,subprocess,tempfile,re
from pathlib import Path
from statistics import median
if __package__:
    from . import sv_depth
else:
    import sv_depth

def exclusions(keys,mask):
    spans=defaultdict(list)
    for c,a,z,t,_ in keys:
        if t in ('DEL','DUP','INV'):spans[c].append((a,z))
        else:spans[c].append((a-200,a+200))
    for c,(starts,ends) in (mask or {}).items():spans[c].extend(zip(starts,ends))
    idx={}
    for c,regions in spans.items():
        x=[];y=[]
        for a,z in sorted(regions):
            if y and a<=y[-1]:y[-1]=max(y[-1],z)
            else:x.append(a);y.append(z)
        idx[c]=(x,y)
    return idx

def clear(idx,c,a,z):
    x,y=idx.get(c,((),()))
    j=bisect_right(y,a)
    return j==len(x) or x[j]>=z

def controls(lengths,keys,mask,n=512):
    idx=exclusions(keys,mask)
    rng=random.Random(1901)
    chroms=sorted(c for c in lengths if c.removeprefix('chr') in sv_depth.AUTOSOMES and lengths[c]>=200000)
    if not chroms:return []
    weights=[lengths[c] for c in chroms]
    blocks=set();result=[]
    for c in rng.choices(chroms,weights,k=n*30):
        tile=rng.randrange(lengths[c]//20000)
        a=tile*20000+5000
        if (c,tile) in blocks or not clear(idx,c,a,a+4000):continue
        blocks.add((c,tile))
        for size in (100,300,800,2000):
            result.append((c,a,a+size));a+=size+100
        if len(blocks)==n:break
    return sorted(result)

def segments(keys,lengths,mask):
    groups=[];idx=exclusions([],mask)
    for k in sorted(keys):
        c,a,z,t,i=k
        if t not in ('DEL','DUP') or c.removeprefix('chr') not in sv_depth.AUTOSOMES:continue
        if groups and groups[-1][0]==c and a<groups[-1][2]:
            groups[-1][2]=max(groups[-1][2],z);groups[-1][3].append(k)
        else:groups.append([c,a,z,[k]])
    plans={}
    for c,a,z,events in groups:
        if len(events)<2:continue
        pts=sorted({p for k in events for p in k[1:3]})
        pts=[max(0,a-6000)]+pts+[min(lengths[c],z+6000)]
        for j,(x,y) in enumerate(zip(pts,pts[1:])):
            width=min(300,(y-x)//9)
            wins=[]
            if width>=50:
                for i in range(7):
                    s=x+width+(y-x-3*width)*i//6
                    if clear(idx,c,s,s+width):wins.append((c,s,s+width))
            ids=tuple(sorted(k[4] for k in events if k[1]<=x and k[2]>=y))
            plans[c,a,z,j,x,y,ids]=wins
    return plans

def paired(bam,sam,windows):
    """One indexed multi-region pass. Count aligned M, = and X bases only."""
    if not windows:return {}
    wins=sorted(set(windows));by=defaultdict(list);dp={w:[0,0] for w in wins}
    for w in wins:by[w[0]].append(w)
    lookup={c:([w[1] for w in ws],max(w[2]-w[1] for w in ws)) for c,ws in by.items()}
    with tempfile.TemporaryDirectory() as folder:
        bed=Path(folder)/'plan.bed'
        bed.write_text(''.join('%s\t%d\t%d\n'%w for w in wins))
        with subprocess.Popen([sam,'view','-M','-L',bed,'-F','0xF04',bam],stdout=subprocess.PIPE) as p:
            for line in p.stdout:
                r=line.split(b'\t',6);c=r[2].decode();a=int(r[3])-1;high=20<=int(r[4])<255
                starts,width=lookup[c]
                for n,op in re.findall(rb'(\d+)([MIDNSHP=X])',r[5]):
                    z=a+int(n)
                    if op in b'M=X':
                        for w in by[c][bisect_right(starts,a-width):bisect_left(starts,z)]:
                            v=max(0,min(z,w[2])-max(a,w[1]))
                            dp[w][0]+=v
                            if high:dp[w][1]+=v
                    if op in b'MDN=X':a=z
            if p.wait():raise ValueError('samtools regional coverage failed')
    return {w:(lo/(w[2]-w[1]),hi/(w[2]-w[1])) for w,(lo,hi) in dp.items()}

def gc_index(fasta,windows):
    idx={}
    for s in Path(str(fasta)+'.fai').read_text().splitlines():
        ch,n,o,b,line=s.split()[:5]
        idx[ch.removeprefix('chr')]=tuple(map(int,(n,o,b,line)))
    gc={}
    with Path(fasta).open('rb') as fh:
        for w in sorted(set(windows)):
            ch,a,z=w
            n,o,b,line=idx[ch.removeprefix('chr')]
            if not 0<=a<z<=n:raise ValueError('Window exceeds reference')
            start=o+a//b*line+a%b
            end=o+(z-1)//b*line+(z-1)%b+1
            fh.seek(start)
            seq=b''.join(fh.read(end-start).split()).upper()
            if len(seq)!=z-a:raise ValueError('Reference index mismatch')
            if not seq.strip(b'ACGT'):gc[w]=(seq.count(b'C')+seq.count(b'G'))/len(seq)
    return gc

def band(w):
    width=w[2]-w[1]
    return 100 if width<200 else 300 if width<550 else 800 if width<1400 else 2000

def mad(vals):
    m=median(vals)
    return median(abs(x-m) for x in vals)

def fit(ctrl,dp,gc):
    # One observation per width in each sampled block. Avoid extrapolation.
    bins=defaultdict(list);allbins=defaultdict(list)
    for w in ctrl:
        a,b=dp[w]
        if w not in gc or b<10 or b<.8*a:continue
        key=(band(w),int(gc[w]*10))
        bins[key].append((a,b));allbins[key[0]].append((a,b))
    center={k:tuple(map(median,zip(*v))) for k,v in allbins.items() if len(v)>=60}
    model={k:tuple(map(median,zip(*v))) for k,v in bins.items() if len(v)>=12 and k[0] in center}
    return model,center,bins

def summarize_segments(plans,dp):
    clusters=defaultdict(list)
    for (c,a,z,j,x,y,ids),wins in plans.items():
        m=[median(dp[w][q] for w in wins) if len(wins)>=5 else '' for q in (0,1)]
        clusters[c,a,z].append((j,x,y,ids,len(wins),m))
    for (c,a,z),rows in clusters.items():
        left,right=rows[0][-1],rows[-1][-1]
        good=all(x!='' and x>=10 for x in left+right) and all(max(l,r)<=1.5*min(l,r) for l,r in zip(left,right))
        for j,x,y,ids,n,m in rows:
            ratios=[2*v/(l+r) if good and v!='' else '' for v,l,r in zip(m,left,right)]
            yield (c,a,z,j,x,y,','.join(ids),n,*m,*ratios,'descriptive' if ratios[0]!='' else 'unreliable')

FIELDS='pre_calibration pre_reason gc_status corrected_q0 corrected_q20 center_mad_q20 global_rd_q20 flank_global_q20 gc_median coherent_fraction'.split()
def calibrate(out,plans,tech,lo,hi,bam,sam,lengths,mask,fasta,precomputed):
    from .sv_results import write_tsv
    from time import monotonic
    start=monotonic()
    ctrl=[];parts={};dp={};gc={}
    if plans and fasta and (bam or precomputed is not None):
        ctrl=controls(lengths,tech,mask)
        parts=segments(plans,lengths,mask)
        allwins=set(ctrl).union(*(set(w) for w in parts.values()))
        dp=paired(bam,sam,allwins) if precomputed is None else precomputed
        if set(dp)!=allwins:raise ValueError('Calibration windows changed')
        gc=gc_index(fasta,allwins|set(lo))
    model,center,bins=fit(ctrl,dp,gc)
    part_fields='chrom cluster_start cluster_end segment start end events windows q0 q20 rd0 rd20 status'.split()
    write_tsv(out/'rd_segments.tsv',part_fields,(dict(zip(part_fields,r)) for r in summarize_segments(parts,dp)))
    fields='width gc_decile valid median0 median20 mad20 model_available'.split()
    write_tsv(out/'rd_calibration.tsv',fields,(dict(zip(fields,(*k,len(v),*map(median,zip(*v)),mad([x[1] for x in v]),int(k in model)))) for k,v in sorted(bins.items())))
    write_tsv(out/'rd_controls.tsv','chrom start end gc q0 q20'.split(),(dict(chrom=w[0],start=w[1],end=w[2],gc=gc.get(w,''),q0=dp[w][0],q20=dp[w][1]) for w in ctrl))
    return (gc,model,center),dict(controls=len(ctrl),valid=sum(map(len,bins.values())),bins=len(model),segments=len(parts),seconds=round(monotonic()-start,3),cached=precomputed is not None)

def adjusted(key,gt,groups,lo,hi,model,raw):
    gc,curve,center=model
    verdict,reason=raw[-3:-1]
    mid=groups[1]
    t=key[3];ws=sum((list(g) for g in groups),[])
    available=[gc[w] for w in mid if w in gc]
    midgc=median(available) if available else ''
    noise=mad([hi[w] for w in mid])
    if any(w not in gc or (band(w),int(gc[w]*10)) not in curve for w in ws):
        return raw,('sparse' if curve else 'unavailable','','',noise,'','',midgc,'')
    norm={w:tuple(value/base for value,base in zip((lo[w],hi[w]),curve[band(w),int(gc[w]*10)])) for w in ws}
    values=[];agree='';flank='';inside=''
    for q in (0,1):
        a,b,d=[median(norm[w][q] for w in g) for g in groups]
        flank=(a+d)/2;inside=b
        values.append(b/flank if flank else '')
        if q and flank:
            category=sv_depth.depth_category(t,b/flank)
            agree=sum(sv_depth.depth_category(t,norm[w][q]/flank)==category for w in mid)/len(mid)
    if verdict in ('strong','limited'):
        exp=1+gt.count('1')*(-.5 if t=='DEL' else .5)
        if any(v=='' or sv_depth.depth_category(t,v)!='supports' or abs(v-exp)>=.25 for v in values):
            verdict,reason='uncertain','gc_disagreement'
        elif not .75<=flank<=1.25 or abs(inside-exp)>=.25 or agree<2/3:
            verdict,reason='limited','global_or_window_variation'
    return (*raw[:-3],verdict,reason,raw[-1]),('calibrated',*values,noise,inside,flank,midgc,agree)
