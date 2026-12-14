"""Read-only evidence supplement. Never mutates a clinical tier or observed phenotype."""
import sqlite3,json,hashlib
from collections import defaultdict,Counter
from contextlib import closing
from html import escape
from .sv_results import read_rows,write_tsv
from . import tissue_map

TABLE="knowledge_evidence.tsv"
FIELDS="sv_id caller_id tier gene source record_id disease inheritance evidence association review".split()

def connect(folder,context):
    manifest=json.loads((folder/'manifest.json').read_text())
    db=folder/'clinical.sqlite'
    if (manifest.get('schema')!=1 or manifest.get('assembly')!='GRCh38'
        or manifest['routing_sha256']!=context.get('knowledge',{}).get('sha256')
        or manifest['mapping_sha256']!=tissue_map.SHA
        or hashlib.sha256(db.read_bytes()).hexdigest()!=manifest['database_sha256']):
        raise ValueError("Evidence snapshot incompatible or corrupt.")
    con=sqlite3.connect(db.resolve().as_uri()+'?mode=ro&immutable=1',uri=True)
    con.row_factory=sqlite3.Row
    con.execute('pragma query_only=on')
    return con,manifest

def distinct_terms(db,terms):
    ancestors={}
    for term in set(terms):
        if not db.execute('select 1 from term where id=? and obsolete=0',(term,)).fetchone():continue
        ancestors[term]={r[0] for r in db.execute("""with recursive anc(x) as
            (select parent from parent where child=? union select p.parent from parent p join anc on p.child=anc.x)
            select x from anc""",(term,))}
    return sorted(set(ancestors)-set().union(*ancestors.values())),ancestors

def region_match(start,end,left,right):
    # VCF anchor excluded, ClinGen interval 1-based inclusive.
    if start+1==left and end==right:return 'exact_coordinates'
    overlap=min(end,right)-max(start,left-1)
    if overlap<=0:return None
    if start<left and end>=right:return 'contains_region'
    if 10*overlap>=9*max(end-start,right-left+1):return 'reciprocal_90'
    return 'partial_overlap'

def review(output,context,folder,panel_id=None):
    db,manifest=connect(folder,context)
    with closing(db):
        independent,anc=distinct_terms(db,context['hpo'])
        excluded=set(context['excluded_hpo'])
        from .clinical_triage import context_relevance
        direct={}
        priority=['panel_overlap','hpo_secondary','hpo_match','disease_group','disease_match']
        for e in context['panel']:
            relation=context_relevance(context,e)
            for m in [e['disease'],*e.get('disease_aliases',[])]:
                if m.startswith('MONDO:'):
                    key=(e['gene'].upper(),m,e['inheritance'])
                    direct[key]=max(relation,direct.get(key,'panel_overlap'),key=priority.index)
        panels=defaultdict(list)
        if panel_id:
            for r in db.execute('select * from panel where id=?',(str(panel_id),)):
                panels[r['symbol'].upper()].append(r)
            if not panels:raise ValueError('Unknown specialty panel ID')
        mechanisms=defaultdict(list)
        for r in db.execute("""select m.* from mechanism m join gene_disease g
                    on m.hgnc=g.hgnc and m.mondo=g.mondo and m.inheritance=g.inheritance
                    and upper(m.symbol)=upper(g.symbol) order by m.g2p_id"""):
            mechanisms[r['symbol'].upper()].append(r)
        regions=defaultdict(list)
        for r in db.execute("select * from region where chrom is not null and (hi='3' or ts='3')"):
            regions[r['chrom']].append(r)
        functional=set()
        genes_file=output/'candidate_sv_genes.tsv'
        if genes_file.exists():
            for g in read_rows(genes_file):
                if g['consequence'] in ('Overlap exon','Overlap all gene') and float(g['tdr'])>=0.25:
                    functional.add((g['sv_id'],g['gene_symbol'].upper()))
        rows=[]
        for event in read_rows(output/'clinical_sv_review.tsv'):
            prefix=[event['sv_id'],event['caller_id'],event['tier']]
            def add(*data):
                rows.append(dict(zip(FIELDS,prefix+list(data))))
            for gene in sorted(set(event['genes'].upper().split(','))):
                for p in panels.get(gene,()):
                    add(gene,'PanelApp',str(p['id'])+' v'+p['version'],p['name'],p['inheritance'],
                        {'3':'green','2':'amber','1':'red','0':'unrated'}.get(p['confidence'],'unknown'),
                        'explicit_panel','membership_only')
                for m in mechanisms.get(gene,()):
                    key=(gene,m['mondo'],m['inheritance'])
                    # Context and out-of-context assertions remain separate.
                    if key not in direct and gene not in panels and gene not in context.get('_extra',{}):
                        if (event['sv_id'],gene) not in functional or event['sv_type'] not in ('DEL','DUP') or int(event['end_1based'])-int(event['start_1based'])>=10000000:continue
                    mode=direct.get(key,'other_disease')
                    flag='review_only'
                    if context['inheritance'] not in ('unknown',m['inheritance']):flag='inheritance_mismatch'
                    if m['confidence'] in ('refuted','disputed'):flag='conflicting_evidence'
                    add(gene,'G2P',m['g2p_id'],m['mondo'],m['inheritance'],
                        ' | '.join([m['mechanism'],m['confidence'],m['consequence'],m['support'],m['pmids']]),mode,flag)
            kind=event['sv_type']
            if kind in ('DEL','DUP'):
                score='hi' if kind=='DEL' else 'ts'
                for r in regions.get(event['chromosome'],()):
                    if r[score]!='3':continue
                    match=region_match(int(event['start_1based']),int(event['end_1based']),r['start'],r['end'])
                    if match:
                        add('','ClinGen',r['isca'],r[score+'_id'],'',score.upper()+'=3 | '+r['name']+' | '+r['reviewed'],
                            match,'coordinate_review_only')
        write_tsv(output/TABLE,FIELDS,rows)
        ph=[]
        if independent or excluded:
            for mondo in sorted({m for (_,m,_),relation in direct.items() if relation!='panel_overlap'}):
                for r in db.execute("select * from disease_phenotype where mondo=? and aspect='P'",(mondo,)):
                    code=r['hpo']
                    if code in excluded:state='patient_excluded'
                    elif code in independent:state='observed_exact'
                    elif any(code in anc[h] for h in independent):state='observed_descendant'
                    else:continue
                    ph.append(dict(mondo=mondo,hpo=code,relation=state,interpretation=('source_negated' if r['qualifier']=='NOT' else 'patient_negative' if state=='patient_excluded' else 'review_only'),qualifier=r['qualifier'],frequency=r['frequency'],
                                   onset=r['onset'],evidence=r['evidence'],reference=r['reference'],external=r['external']))
        write_tsv(output/'phenotype_evidence.tsv','mondo hpo relation interpretation qualifier frequency onset evidence reference external'.split(),ph)
        stats=dict(version=manifest['version'],sha256=manifest['database_sha256'],panel_id=panel_id,
                   records=dict(Counter(r['source'] for r in rows)),independent_hpo=independent,phenotype_records=len(ph),
                   unknown_hpo=sorted(set(context['hpo'])-set(anc)),clinical_effect='none')
        return stats

def section(stats):
    if not stats:return ''
    counts=stats['records']
    c=stats.get('candidates')
    front='' if not c else (
        f'<details><summary>补充检索 · 待复核 {c["review"]} 个事件 · 疾病关联待核 {c["hypotheses"]} 个事件</summary>'
        f'<p>筛选前保护 {c["protected"]}，技术或频率等条件拦截 {c["blocked"]}，仅供查阅 {c["appendix"]}。'
        '同一事件可有多条证据。疾病组、面板收录或可能的功能缺失均不能确认病因。未匹配频率不等于零。以下记录不改变原分级。</p>'
        '<a href="kb_candidate_review.tsv">补充复核</a> · <a href="kb_hypotheses.tsv">疾病关联待核</a> · '
        '<a href="kb_candidate_audit.tsv">全部判据</a></details>')
    return front+('<details><summary>独立知识证据 · '+escape(stats['version'])+'</summary><p>'
        + ' · '.join(escape(k)+' '+str(counts.get(k,0))+' 条' for k in ('G2P','PanelApp','ClinGen'))
        + '。仅核对已列事件。面板收录、跨病机制和区域重叠均不自动改变分级。'
        + '同一事件可能有多条断言。表型中的 NOT 是来源标记。</p>'
        + '<a href="knowledge_evidence.tsv">机制、面板及区域证据</a> · <a href="phenotype_evidence.tsv">表型原始证据</a></details>')
