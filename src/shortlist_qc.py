"""Supplemental population and technical checks for research hypotheses only."""
from pathlib import Path
from collections import defaultdict
import gzip, hashlib, subprocess, re
from . import exploration as ex

SHA="24168f8bbe8c1ffbf7c86dda3c8716744c66ea4d9d471611b93f8434c722312c"
AUTOSOMES={"chr"+str(i) for i in range(1,23)}
VERSION="common38-retrocopy-20261216.2"
FIELDS="screen_flags external_af external_match mane_transcript intron_matches junction_fragments exon_intron_ratio read_check".split()
LITERATURE={("chr6",32827726,32827903,"DEL"):"UKB=0.244|1KG_EUR=0.269|doi:10.1186/s12920-022-01268-y"}

def read_db(path=Path(__file__).with_name("common38.tsv.gz")):
    if hashlib.sha256(path.read_bytes()).hexdigest()!=SHA:
        raise ValueError("common38.tsv.gz failed integrity check")
    db=defaultdict(list)
    with gzip.open(path,'rt') as h:
        for line in h:
            ch,a,b,t,g,p=line.rstrip().split('\t')
            db[ch,t,int(a)].append((int(b),g,p))
    return db

def match(db,ch,a,b,t):
    """No cross-type or broad overlap transfer. Project proxy requires exact coordinates."""
    hits=[]
    for start in range(a-5,a+6):
        for end,g,p in db.get((ch,t,start),()):
            if abs(end-b)>5 or 10*(min(end,b)-max(start,a))<9*max(b-a,end-start):
                continue
            exact=(start,end)==(a,b)
            if g!='.': hits.append((start,end,'gnomAD2.1_lift38='+g))
            if exact and p!='.': hits.append((start,end,'paper_annotation='+p))
    if ch=='chr6' and t=='DEL' and abs(a-32827726)<=2 and abs(b-32827903)<=2 and abs(b-a-177)<=1:
        hits.append((32827726,32827903,LITERATURE['chr6',32827726,32827903,'DEL']))
    return (';'.join(x[2] for x in hits),';'.join('%d-%d'%x[:2] for x in hits))

def read_check(context,chrom,exons):
    """Transcript-aligned evidence is descriptive, never establishes insertion locus."""
    if not context:return {'read_check':'no_alignment'}
    bam,sam,fa,prefix=context
    start,end=exons[0][0],exons[-1][1]
    if end-start>120000 or len(exons)>80:return {'read_check':'size_limit'}
    reg=prefix+chrom.removeprefix('chr')+f':{start+1}-{end}'
    def run(args):
        return subprocess.check_output([str(sam),*args],text=True,timeout=20,stderr=subprocess.DEVNULL)
    try:
        ref=''.join(run(['faidx',str(fa),reg]).splitlines()[1:]).upper()
        if len(ref)!=end-start:return {'read_check':'reference_unavailable'}
        joins=[];inside=[];outside=[]
        for l,h in exons:
            inside.append((l-start,h-start))
        for (l,x),(y,h) in zip(exons,exons[1:]):
            if y-x>60:outside.append((x-start+30,y-start-30))
            if min(x-l,h-y)>=15 and y>x:
                s=ref[x-start-15:x-start]+ref[y-start:y-start+15]
                if len(s)==30 and set(s)<=set("ACGT") and s not in ref:joins.append(s)
        dep=[0]*(end-start+1)
        support=[set() for s in joins]
        for line in run(['view','-q','20','-F','3844',str(bam),reg]).splitlines():
            f=line.split('\t')
            pos=int(f[3])-1-start
            for i,seq in enumerate(joins):
                if seq in f[9]:support[i].add(f[0])
            for n,op in re.findall(r'(\d+)([A-Z=])',f[5]):
                n=int(n)
                if op in 'M=X':
                    x,y=max(0,pos),min(len(ref),pos+n)
                    if y>x:dep[x]+=1;dep[y]-=1
                if op in 'MDN=X':pos+=n
        for i in range(1,len(dep)):dep[i]+=dep[i-1]
        def mean(windows):
            return sum(sum(dep[x:y]) for x,y in windows)/max(1,sum(y-x for x,y in windows))
        intron=mean(outside)
        return dict(read_check='measured' if intron>=5 else 'low_depth',
                    junction_fragments=','.join(str(len(s)) for s in support),
                    exon_intron_ratio=round(mean(inside[1:-1])/intron,3) if intron>=5 else '')
    except (OSError,subprocess.SubprocessError):
        return {'read_check':'unavailable'}

def scan(pairs,burden,exons,mane,context=None):
    db=read_db()
    intervals=defaultdict(set)
    for r in burden:
        if r['SVTYPE']=='DEL' and r['FT']=='PASS' and r['gt'].replace('|','/') in ('0/1','1/0','1/1'):
            intervals[r['CHROM']].add((int(r['START']),int(r['END'])))
    transcripts={};cache={};out={}
    for r,a in pairs:
        key=ex.gene_key(a)
        ch,x,y,t=ex.coord(a);x,y=int(x),int(y)
        af,coords=match(db,ch,x,y,t)
        flags=['common_supplement'] if af else []
        fields=dict(external_af=af,external_match=coords,read_check='not_triggered')
        if t=='DEL' and r['rd_state']!='supports' and r.get('dual_class') not in ('strong','supports'):
            weak=(r['imprecise']=='1' and r['SR'] in ('','0','.') and r['integrated_technical']=='exploratory')
            ratios=[r.get(k) for k in ('q0_ratio','q20_ratio')]
            # Missing alignment and sex chromosome windows do not supply diploid evidence.
            if (weak and ch in AUTOSOMES and r['gt'].replace('|','/') in ('0/1','1/0')
                    and all(v not in (None,'') and .80<=float(v)<=1.20 for v in ratios)
                    and all(not r.get(k) or float(r[k])>=.70 for k in ('corrected_q0','corrected_q20'))):
                flags.append('imprecise_no_sr_near_neutral_depth')
            g=a['ENSG']
            for tx,raw in exons.get(g,{}).items():
                if mane.get(tx)!='MANE_Select':continue
                k=(ch,g,tx)
                if k not in transcripts:
                    blocks=sorted(set((l-1,h) for l,h in raw))
                    matches=set();introns=0
                    for (_,u),(v,_) in zip(blocks,blocks[1:]):
                        if v-u<30:continue
                        m={(l,h) for l,h in intervals[ch] if abs(l-u)<=5 and abs(h-v)<=5}
                        if m:introns+=1; matches.update(m)
                    transcripts[k]=(blocks,matches,introns)
                blocks,matches,n=transcripts[k]
                if n<2 or len(matches)<2:continue
                if (x,y) in matches:flags.append('retrocopy_pattern')
                elif weak and any(x<h and y>l for l,h in matches):flags.append('retrocopy_overlap')
                else:continue
                if k not in cache:cache[k]=read_check(context,ch,blocks)
                fields.update(cache[k],mane_transcript=tx,intron_matches=n)
                break
        fields['screen_flags']=';'.join(flags)
        out[key]=fields
    return out
