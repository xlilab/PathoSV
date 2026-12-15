"""Separate, opt-in event retrieval. No clinical tier assignment."""
from collections import defaultdict
from contextlib import closing
from time import monotonic
from . import evidence_kb as kb, syndrome, recurrence
from .sv_results import write_tsv

KEY='CHROM START END SVTYPE Call_ID'.split()
FIELDS=KEY+'gene source record scope gencc disease_id inheritance mechanism strength support consequence gt technical depth af_status af gate annotation exon tdr mods interpretation queue baseline'.split()

def discover(out,calls,refs,ctx):
    from . import clinical_triage as c
    started=monotonic()
    db,manifest=kb.connect(ctx['_kb_folder'],ctx)
    panel=ctx.get('_panel_id')
    green={}
    rules=defaultdict(list)
    group=ctx.get('_descendants',set())
    direct={ctx['disease'].upper()}
    for e in ctx['panel']:
        if c.context_relevance(ctx,e)=='disease_match':
            direct.update(x for x in e.get('disease_aliases',[]) if x.startswith('MONDO:'))
    with closing(db):
        if panel:
            for r in db.execute("select * from panel where id=? and confidence='3'",(panel,)):
                g=r['symbol'].upper()
                green[g]=r['hgnc']
                rules[g].append(dict(source='PanelApp',record=panel+' v'+r['version'],scope='explicit_panel',strength='green',inheritance=r['inheritance']))
            if not green:raise ValueError('Unknown panel or no green entries')
        for r in db.execute("""select m.*,exists(select 1 from gene_disease g where
            m.hgnc=g.hgnc and upper(m.symbol)=upper(g.symbol) and m.mondo=g.mondo and m.inheritance=g.inheritance) linked
            from mechanism m where confidence in ('strong','definitive') order by g2p_id"""):
            g=r['symbol'].upper()
            m=r['mondo']
            if not m or not m.startswith('MONDO:') or not r['hgnc']:continue
            if m in direct:scope='direct'
            elif m in group:scope='group'
            elif any(m in e.get('disease_aliases',[]) for e,_ in ctx.get('_extra',{}).get(g,())):scope='group_hypothesis'
            elif green.get(g)==r['hgnc']:scope='panel_only'
            elif (r['mechanism']=='loss of function' and r['inheritance'] in ('AD','AR')
                  and 'absent gene product' in r['consequence'].lower()):scope='mechanism_only'
            else:continue
            rules[g].append(dict(source='G2P',record=r['g2p_id'],scope=scope,gencc='linked' if r['linked'] else 'independent',
                disease_id=m,strength=r['confidence'],**{k:r[k] for k in ('inheritance','mechanism','support','consequence')}))
        regions=defaultdict(list)
        for r in db.execute("select * from region where chrom is not null and (hi='3' or ts='3') order by isca"):
            regions[r['chrom']].append(r)
    genes=c.Intervals((r['CHROM'],int(r['START']),int(r['END']),r['SYMBOL'].upper())
                      for r in c.rows(refs['gene']) if r['SYMBOL'].upper() in rules)
    hits={}
    pairs={}
    for k in calls:
        chrom,a,b,kind,_=k
        if kind not in ('DEL','DUP','INS','INV') or b<=a:continue
        gs={g for l,h,g in genes.query(chrom,a,a if kind=='INS' else b)
            if (a<h and b>l if kind in ('DEL','DUP') else l<a<h or (kind=='INV' and l<b<h))}
        rows=[dict(rule,gene=g) for g in sorted(gs) for rule in rules[g]
              if rule['scope']!='mechanism_only' or kind=='DEL']
        gs={r['gene'] for r in rows}
        if gs:pairs[k]=gs
        if kind in ('DEL','DUP'):
            direction='hi' if kind=='DEL' else 'ts'
            for r in regions[chrom]:
                if r[direction]!='3':continue
                match=kb.region_match(a,b,r['start'],r['end'])
                if match and match!='partial_overlap':
                    rows.append(dict(source='ClinGen',record=r['isca'],scope=match,mechanism=direction.upper(),strength='3',disease_id=r[direction+'_id']))
        if rows:hits[k]=rows
    ctx['_front']=dict(hits=hits,pairs=pairs,calls={k:calls[k] for k in pairs},seconds=monotonic()-started)
    write_tsv(out/'kb_protected.tsv',KEY,(calls[k] for k in hits))

def decide(r,kind,gt,inheritance,item,threshold):
    if r['source']=='ClinGen':return 'direction_coordinate_only','review'
    if r['source']=='PanelApp':return 'membership_only','appendix'
    if r['inheritance'] not in ('AD','AR','XL'):return 'unknown_inheritance','appendix'
    if inheritance not in ('unknown',r['inheritance']):return 'inheritance_mismatch','appendix'
    if r['inheritance']=='AR' and gt.replace('|','/')!='1/1':return 'second_allele_required','appendix'
    if r['inheritance']=='XL':return 'ploidy_unresolved','appendix'
    if r['mechanism']!='loss of function':return 'mechanism_unresolved','appendix'
    if kind!='DEL':return 'loss_not_established','appendix'
    if 'absent gene product' not in r['consequence'].lower():return 'consequence_unresolved','appendix'
    if not item.get('exon_hit') or (item.get('tdr') or 0)<threshold:return 'functional_evidence_insufficient','appendix'
    if r['scope'] not in ('direct','group'):return 'disease_link_unconfirmed','hypothesis'
    return 'possible_loss_requires_validation','review'

def finish(out,ctx,technical,branch,counts,bg,baseline):
    from . import clinical_triage as c
    f=ctx['_front']
    extra=c.merge_annotations(f.get('paths',[]))
    results=[]
    queues=defaultdict(set)
    sources=defaultdict(set)
    for k,rules in sorted(f['hits'].items()):
        rec=technical.get(k,{})
        gate='sample_qc' if ctx['sample_qc']=='fail' else syndrome.gate(k,rec,counts,bg,c.HIGH_AF_REVIEW)
        if recurrence.block(ctx,k):gate='raw_recurrence'
        if k in ctx.get('_rd_hold',set()):gate='integrated_review'
        count=counts.get(k[:4])
        af='no_match' if count==0 else 'matched' if count and count>0 else 'unknown'
        for r in rules:
            g=r.get('gene','')
            item=branch.get(k,{}).get(g) or extra.get(k,{}).get(g,{})
            ann='region' if not g else 'reused' if g in branch.get(k,{}) else 'targeted' if item else 'missing' if gate=='pass' else 'skipped'
            gt=rec.get('gt','')
            reason,q=decide(r,k[3],gt,ctx['inheritance'],item,c.FUNCTIONAL_TDR)
            if gate!='pass':reason,q='blocked_'+gate,'blocked'
            elif q in ('review','hypothesis') and k[2]-k[1]>=c.DEPTH_CNV and rec.get('depth_evidence')!='supports':reason,q='depth_pending','appendix'
            elif q in ('review','hypothesis') and rec.get('technical_tier')!='high_confidence':reason,q='technical_review','appendix'
            if q in ('hypothesis','review') and af=='no_match':
                reason+=';frequency_unconfirmed'
            queues[q].add(k)
            sources[r['source']].add(k)
            results.append(dict(zip(KEY,k),**r,gt=gt,technical=rec.get('technical_tier',''),depth=rec.get('depth_evidence',''),
                af_status=af,af=bg.get(k,'') if af=='matched' else '',gate=gate,annotation=ann,exon=item.get('exon_hit',''),
                tdr=item.get('tdr',''),mods=item.get('mods',''),interpretation=reason,queue=q,baseline=baseline.get(k,'absent')))
    write_tsv(out/'kb_candidate_audit.tsv',FIELDS,results)
    write_tsv(out/'kb_candidate_review.tsv',FIELDS,(r for r in results if r['queue']=='review'))
    hypotheses=queues['hypothesis']-queues['review']
    write_tsv(out/'kb_hypotheses.tsv',FIELDS,(r for r in results if r['queue']=='hypothesis' and
              (r['CHROM'],r['START'],r['END'],r['SVTYPE'],r['Call_ID']) in hypotheses))
    passed=queues['review']|queues['appendix']|hypotheses
    return dict(protected=len(f['hits']),by_source={s:len(keys) for s,keys in sources.items()},outside_main=len(f['hits'].keys()-baseline.keys()),
        passed=len(passed),review=len(queues['review']),review_outside_main=len(queues['review']-baseline.keys()),
        hypotheses=len(hypotheses),appendix=len(passed-queues['review']-hypotheses),blocked=len(queues['blocked']),target_requested=len(f.get('requested',set())),
        target_annotated=sum(any(g in extra.get(k,{}) for g in f['pairs'][k]) for k in f.get('requested',set())),
        seconds=round(f['seconds'],3))
