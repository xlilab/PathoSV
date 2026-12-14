"""Matched Q0/Q20 coverage and conservative evidence classes for simple CNVs."""
from collections import defaultdict,Counter
from statistics import median
from time import monotonic
from . import rd_sample,sv_depth as depth,adaptive_rd
from .sv_results import read_rows,write_tsv

FIELDS='q0_left q0_inside q0_right q0_ratio q0_qc q20_left q20_inside q20_right q20_ratio q20_qc retain_inside retain_flank dual_class dual_reason overlapping_ids'.split()
def ratio(a,b):
    return a/b if b else ''
def metrics(groups,cov,t):
    l,c,r=[[cov[w] for w in side] for side in groups]
    a,b,d=map(median,(l,c,r))
    value=ratio(2*b,a+d)
    _,qc=depth.evaluate(groups,cov,t)
    # Retain usable direction only if both independent flanks agree.
    safe=min(a,d)>=10 and max(a,d)<=1.5*min(a,d)
    stable=all(5*sum(abs(x-m)<=.25*m for x in v)>=3*len(v) for v,m in [(l,a),(r,d)])
    agrees=safe and stable and all(depth.depth_category(t,b/m)=='supports' and
        3*sum(depth.depth_category(t,x/m)=='supports' for x in c)>=2*len(c) for m in (a,d))
    return [a,b,d,value,qc],agrees

def score(key,gt,groups,lo,hi,partners=()):
    ch,a,z,t,i=key
    m0,ok0=metrics(groups,lo,t)
    m2,ok2=metrics(groups,hi,t)
    inside=ratio(m2[1],m0[1]);side=ratio(m2[0]+m2[2],m0[0]+m0[2])
    both=all(m[-1]=='measured' for m in (m0,m2))
    verdict='uncertain';why='window_qc'
    values=[m[3] for m in (m0,m2)]
    gt=gt.replace('|','/')
    if '' not in values:
        v,w=values
        dirs=[depth.depth_category(t,x) for x in values]
        expected=(2+(-1 if t=='DEL' else 1)*gt.count('1'))/2
        fit=gt in ('0/1','1/0','1/1') and all(abs(x-expected)<.25 for x in values)
        if set(dirs)=={'supports','discordant'} or (abs(v-w)>=.4 and 'supports' in dirs):
            why='mapq_sensitive'
        elif partners and t=='DEL' and gt in ('0/1','1/0') and min(v,w)<.25:
            why='overlap_dosage'
        elif both and dirs==['discordant']*2:
            verdict,why='discordant','both_disagree'
        elif dirs==['supports']*2:
            if not fit:why='genotype_model'
            elif both:verdict,why='strong','both_measured'
            elif ok0 and ok2 and all(m[-1] in ('measured','uneven_flank_depth','variable_flank_depth') for m in (m0,m2)):
                verdict,why='limited','concordant_flanks'
        elif both:why='borderline'
    if partners and verdict=='strong':
        verdict,why='limited','overlap_review'
    # Absolute retention is separate from the normalized depth ratio.
    flank_loss=any(x>0 and y<.5*x for x,y in ((m0[0],m2[0]),(m0[2],m2[2])))
    inside_loss=m0[1]>=10 and inside<.5
    if (flank_loss or inside_loss) and why not in ('mapq_sensitive','overlap_dosage'):
        verdict,why='uncertain','low_absolute_retention'
    return (*m0,*m2,inside,side,verdict,why,','.join(sorted(partners)))

def overlap(keys):
    active=[];out=defaultdict(set)
    for k in sorted(keys):
        ch,a,z,t,i=k
        if t!='DEL':continue
        active=[p for p in active if p[0]==ch and p[2]>a]
        for p in active:
            if 2*(min(z,p[2])-a)>=min(z-a,p[2]-p[1]):
                out[k].add(p[4]);out[p].add(i)
        active.append(k)
    return out

def collect(out,tech,rd,bam,sam,lengths,mask,cache,fasta=None,cal_cache=None,keys=None):
    start=monotonic()
    hi={};lo={};plans={}
    if cache is not None:
        for chrom,a,z,h,l in cache:
            hi[chrom,a,z]=h;lo[chrom,a,z]=l
    elif bam:
        for r in read_rows(out/'adaptive_windows.tsv'):
            hi[r['chrom'],int(r['start']),int(r['end'])]=float(r['coverage'])
        for r in read_rows(out/'sv_depth_windows.tsv'):
            if r['mean_depth']!='':
                hi[r['chromosome'],int(r['start_0based']),int(r['end_exclusive'])]=float(r['mean_depth'])
    if hi:
        for k,r in tech.items():
            ch,a,z,t,i=k
            if t not in ('DEL','DUP') or z-a<200:continue
            qc=rd[k][1] if k in rd else r.get('local_depth_qc')
            if qc not in ('measured','uneven_flank_depth','variable_flank_depth','low_flank_depth','variable_event_depth'):continue
            groups=adaptive_rd.windows(ch,a,z,lengths[ch],mask)
            if not all(groups) or not all(w in hi for g in groups for w in g):
                raise ValueError('Missing matched depth windows for '+i)
            plans[k]=groups
        if cache is None:lo=depth.measure_windows(bam,sam,plans,0)
    if any(lo[w]+1e-8<hi[w] for w in lo):raise ValueError('Incompatible Q0 and Q20 windows')
    partners=overlap(plans)
    calibration,stats=rd_sample.calibrate(out,plans,keys if keys is not None else tech,lo,hi,bam,sam,lengths,mask,fasta,cal_cache)
    scores={};extras={}
    for k,groups in plans.items():
        gt=tech[k]['gt']
        initial=score(k,gt,groups,lo,hi,partners[k])
        scores[k],adjustment=rd_sample.adjusted(k,gt,groups,lo,hi,calibration,initial)
        extras[k]=(*initial[-3:-1],*adjustment)
    write_tsv(out/'dual_windows.tsv','chrom start end q0 q20'.split(),
              (dict(chrom=w[0],start=w[1],end=w[2],q0=lo[w],q20=hi[w]) for w in sorted(lo)))
    return scores,extras,dict(calibration=stats,events=len(scores),windows=len(lo),seconds=round(monotonic()-start,3),
        cached=cache is not None,classes=Counter(x[-3] for x in scores.values()))
