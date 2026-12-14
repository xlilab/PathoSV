"""GRCh38 Manta aggregate recurrence. No sample identifiers or carrier masks."""
import sqlite3,hashlib,os
from pathlib import Path
from contextlib import closing
from .sv_results import write_tsv
FULL_SHA='b609bf7c0bf454cf4b20a3013616df537e31433423203789641ce3b3506dae97'
FULL_VERSION='GRCh38-Manta-aggregate-20261214-v1'
BUNDLED=Path(__file__).resolve().parent.parent/'recurrence_summary.sqlite'
PUBLIC_SHA='74ccbe099f2b269c5f5f9a8620dd626b63214bf09ab88ae255c1e9b747efd4c2'
PUBLIC_VERSION='GRCh38-Manta-1KG-20261214'
EXTENDED='PATHOSV_RECURRENCE_DB' in os.environ
DEFAULT=Path(os.environ['PATHOSV_RECURRENCE_DB']).resolve() if EXTENDED else BUNDLED
SHA=FULL_SHA if EXTENDED else PUBLIC_SHA
VERSION=FULL_VERSION if EXTENDED else PUBLIC_VERSION
COHORTS={'1KG':196,'GTEx':831} if EXTENDED else {'1KG':196}
DISABLED=False
FIELDS=('original_tier','raw_1kg_n','raw_gtex_n','raw_status','routing')

def lookup(db,ch,a,z,k,extended=True):
    """Exact aggregate counts for the pinned 90% reciprocal-overlap rule."""
    if k not in ('DEL','DUP') or z<=a:
        return ('','','not_applicable')
    length=z-a
    pad=length//9
    params=(ch,k,a-pad,a+pad)
    kg=gt=hits=0
    fields="kg,gt" if extended else "kg,0"
    for x,y,n,m in db.execute('SELECT a,z,'+fields+' FROM counts WHERE ch=? AND k=? AND a BETWEEN ? AND ?',params):
        if 10*(min(z,y)-max(a,x))>=9*max(length,y-x):
            kg+=n
            gt+=m
            hits+=1
    # The builder verifies that at most two calls per sample can match.
    # A correction is an aggregate excess count over a query region.
    if hits>1:
        slack=length//10
        for x,y,ez,sa,lo,hi,n,m in db.execute(
                'SELECT xmax,ymin,end_floor,start_cap,lmin,lmax,'+fields+' FROM excess '
                'WHERE ch=? AND k=? AND xmax BETWEEN ? AND ?',params):
            if lo<=length<=hi and x<=a+slack and y>=z-slack and ez<=z and sa>=a:
                kg-=n
                gt-=m
    if not (0<=kg<=196 and 0<=gt<=831):
        raise ValueError('Invalid aggregate recurrence count')
    return kg,(gt if extended else ''),'recurrent' if kg>=2 or gt>=9 else 'below_screen'

def collect(keys,path):
    if not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest()!=SHA:
        raise ValueError('Missing or incompatible aggregate GRCh38 recurrence index')
    with closing(sqlite3.connect(path.resolve().as_uri()+'?mode=ro&immutable=1',uri=True)) as db:
        return {k:lookup(db,*k[:4],extended=EXTENDED) for k in keys}

def route(r,raw):
    flags=set(r['technical_flags'].split(';'))
    reasons=[]
    cnv=r['sv_type'] in ('DEL','DUP')
    if r['depth_evidence']=='discordant' or flags & {'opposing_cnv','opposing_cnv_boundary','depth_sources_conflict'}:reasons.append('technical_conflict')
    if flags & {'caller_not_pass','sample_not_pass','sample_filter_not_pass'}:reasons.append('caller_filter')
    if (r['sv_type']=='BND' and r['patient_relevance']=='disease_group' and not r['reviewed_sources']
        and not r['clinvar_hints'] and not r['matched_hpo'] and r['population_af_status']=='not_assessed'):
        reasons.append('breakpoint_pending')
    if raw[2]=='recurrent':reasons.append('raw_recurrence')
    if (raw[2] in ('not_assessed','below_screen') and raw[1]==''
        and r['sv_type']=='DUP' and int(r['end_1based'])-int(r['start_1based'])<200
        and r['tier']=='C2' and r.get('patient_relevance')=='disease_group'
        and r.get('mechanism_fit')=='duplication_topology_review'
        and r.get('population_af_status') in ('no_match','not_assessed')
        and r.get('depth_evidence')=='not_assessed'
        and not any(r.get(field) for field in ('reviewed_sources','clinvar_hints','matched_hpo','phase_source'))
        and r.get('phase') not in ('in_trans','in_cis')):
        reasons.append('topology_pending')
    if cnv and int(r['end_1based'])-int(r['start_1based'])>=100000 and r['depth_evidence']!='supports':reasons.append('depth_pending')
    r.update(zip(FIELDS,(r['tier'],*raw,','.join(reasons) or 'unchanged')))
    if not reasons:return
    text={'topology_pending':'仅有疾病组线索的短重复，缺少频率、方向与剂量证据，保留补证','breakpoint_pending':'仅疾病组相关的断点，频率未评估，需复核伙伴端和损伤','technical_conflict':'存在深度或相反拷贝数证据冲突','caller_filter':'调用未通过过滤','raw_recurrence':'原始背景调用反复出现，需区分常见变异与技术伪影','depth_pending':'大型拷贝数变异缺少可靠深度支持'}
    r['reason']+='；'+'；'.join(text[v] for v in reasons)
    r['review_flags']=','.join(filter(None,[r['review_flags'],*reasons]))
    if r['tier'] in ('C1a','C1b','C2'):
        r['tier']='C4' if reasons[0] in ('technical_conflict','caller_filter') else 'C3'

def apply(output,ctx,findings,branch):
    keys={(r['chromosome'],int(r['start_1based']),int(r['end_1based']),r['sv_type'],r['caller_id']) for r in findings}
    keys.update(branch)
    keys.update(ctx.get('_front',{}).get('hits',{}))
    data=collect(keys,ctx.get('_raw_path',DEFAULT))
    ctx['_raw']=data
    from . import rd_review
    audit=output/'sv_burden_audit.tsv'
    qc={}
    if ctx.get('_burden') and audit.exists():
        from .sv_results import read_rows
        from .clinical_triage import eligible_key
        qc={eligible_key(q):q for q in read_rows(audit) if q.get('hold') or q['rd_action'] or q['af_conflict']=='1' or q['rd_state']=='supports' or q.get('dual_class') in ('limited','uncertain','discordant')}
    ctx['_rd_hold']={k for k,q in qc.items() if q.get('hold') or q['rd_action'] in rd_review.HOLD}
    ctx['_integrated']=qc
    for r in findings:
        k=(r['chromosome'],int(r['start_1based']),int(r['end_1based']),r['sv_type'],r['caller_id'])
        route(r,data[k])
        if k in qc:
            rd_review.apply(r,qc[k])
            q=qc[k]
            if q.get('dual_class') in ('strong','limited','uncertain','discordant'):
                r['review_flags']=','.join(filter(None,[r['review_flags'],'dual_'+q['dual_class'],q['dual_reason']]))
                label={'strong':'双口径支持','limited':'有限支持，需复核','uncertain':'不确定','discordant':'双口径反证'}[q['dual_class']]
                r['reason']+='；深度'+label+'（Q0/Q20 '+str(q['q0_ratio'])[:6]+'/'+str(q['q20_ratio'])[:6]+'）'
                if q['dual_class'] in ('limited','uncertain') and q['rd_state']!='conflict':
                    r['depth_evidence']=q['dual_class']
                    r['normalized_depth_ratio']=q['q20_ratio']
                if q['overlapping_ids']:r['reason']+='；重叠缺失，需分段及相位复核'
            if q.get('hold'):
                r['technical_tier']='review_required'
                if r['tier'] in ('C1a','C1b','C2'):r['tier']='C3'
                r['review_flags']=','.join(filter(None,[r['review_flags'],q['hold']]))
                if r['routing']=='unchanged':r['routing']=q['hold']
                if q.get('background_signal'):r['reason']+='；背景BAM反复出现相似信号，频率未确认'
        if r['population_af_status']=='no_match':r['population_af']=''
    held=[r for r in findings if r['tier']!=r['original_tier']]
    held.sort(key=lambda r:(r["tier"],r["chromosome"],int(r["start_1based"]),int(r["end_1based"]),r["sv_type"],r["caller_id"]))
    fields=['sv_id','caller_id','disease_genes','tier',*FIELDS,'depth_evidence','reason','reviewed_sources','clinvar_hints']
    write_tsv(output/'clinical_recheck.tsv',fields,({k:r[k] for k in fields} for r in held))
    ctx['_raw_stats']=dict(version=VERSION,sha256=None if DISABLED else SHA,cohorts=COHORTS,recheck=len(held),
        recurrent=sum(r['raw_status']=='recurrent' for r in held),pending=sum(r['routing']=='depth_pending' for r in held))

def block(ctx,key):
    return ctx.get('_raw',{}).get(key,('','',''))[2]=='recurrent'
